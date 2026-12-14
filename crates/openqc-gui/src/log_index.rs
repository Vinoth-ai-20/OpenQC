//! Virtualized, byte-offset-indexed file-backed log reader for `openqc-gui`.

use std::fs::{self, File};
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

/// Incremental line-offset index over a streaming `.log` file on disk.
#[derive(Debug, Default)]
pub struct FileLogIndex {
    pub path: Option<PathBuf>,
    /// Byte start offset of each complete `\n`-terminated line (always starts with `0`).
    line_starts: Vec<u64>,
    /// Byte length of the file up to and including the last indexed `\n`.
    indexed_bytes: u64,
    /// Trailing bytes after the last `\n` (a partly written line, if any).
    partial_tail: String,
    pub find_query: String,
    pub find_matches: Vec<usize>,
    pub current_match: usize,
    last_search_bytes: u64,
}

impl FileLogIndex {
    pub fn reset(&mut self) {
        self.line_starts.clear();
        self.line_starts.push(0);
        self.indexed_bytes = 0;
        self.partial_tail.clear();
        self.find_matches.clear();
        self.current_match = 0;
        self.last_search_bytes = 0;
    }

    /// Incrementally index any newly appended bytes in `path` (resetting if replaced or truncated).
    pub fn sync_file(&mut self, path: &Path) {
        let path_changed = self.path.as_deref() != Some(path);
        let Ok(meta) = fs::metadata(path) else {
            if path_changed {
                self.path = Some(path.to_path_buf());
                self.reset();
            }
            return;
        };
        let file_len = meta.len();
        if path_changed || file_len < self.indexed_bytes {
            self.path = Some(path.to_path_buf());
            self.reset();
        }
        if self.line_starts.is_empty() {
            self.line_starts.push(0);
        }
        if file_len == self.indexed_bytes && self.partial_tail.is_empty() {
            return;
        }

        let Ok(mut file) = File::open(path) else {
            return;
        };
        if file.seek(SeekFrom::Start(self.indexed_bytes)).is_err() {
            return;
        }
        let mut buf = Vec::new();
        if file.read_to_end(&mut buf).is_err() {
            return;
        }
        let mut last_nl_end = 0usize;
        for (i, &b) in buf.iter().enumerate() {
            if b == b'\n' {
                let next_offset = self.indexed_bytes + (i as u64) + 1;
                self.line_starts.push(next_offset);
                last_nl_end = i + 1;
            }
        }
        self.indexed_bytes += last_nl_end as u64;
        if last_nl_end < buf.len() {
            self.partial_tail = String::from_utf8_lossy(&buf[last_nl_end..])
                .trim_end_matches('\r')
                .to_string();
        } else {
            self.partial_tail.clear();
        }
    }

    /// Total number of renderable lines (complete lines + non-empty partial tail).
    #[must_use]
    pub fn total_lines(&self) -> usize {
        let complete = self.line_starts.len().saturating_sub(1);
        if self.partial_tail.is_empty() {
            complete
        } else {
            complete + 1
        }
    }

    /// Read lines `start..end` (0-based) directly from disk using the byte-offset index.
    #[must_use]
    pub fn read_line_range(&self, start: usize, end: usize) -> Vec<String> {
        let total = self.total_lines();
        if start >= total || start >= end {
            return Vec::new();
        }
        let end = end.min(total);
        let complete = self.line_starts.len().saturating_sub(1);
        let mut out = Vec::with_capacity(end - start);

        if start < complete
            && let Some(ref path) = self.path
            && let Ok(mut file) = File::open(path)
        {
            let disk_end = end.min(complete);
            let start_off = self.line_starts[start];
            let end_off = self.line_starts[disk_end];
            if file.seek(SeekFrom::Start(start_off)).is_ok() {
                let len = (end_off - start_off) as usize;
                let mut chunk = vec![0u8; len];
                if file.read_exact(&mut chunk).is_ok() {
                    let s = String::from_utf8_lossy(&chunk);
                    for line in s.lines() {
                        out.push(line.trim_end_matches('\r').to_string());
                    }
                    // Handle empty lines that `.lines()` might drop at trailing newline
                    while out.len() < disk_end - start {
                        out.push(String::new());
                    }
                }
            }
        }
        if end > complete && !self.partial_tail.is_empty() {
            out.push(self.partial_tail.clone());
        }
        out
    }

    /// Search the entire log file on disk (not just visible lines) for `query` (case-insensitive).
    pub fn search_whole_file(&mut self, query: &str) {
        let trimmed = query.trim();
        let file_bytes = self.indexed_bytes + self.partial_tail.len() as u64;
        if trimmed == self.find_query && self.last_search_bytes == file_bytes {
            return;
        }
        self.find_query = trimmed.to_string();
        self.find_matches.clear();
        self.current_match = 0;
        self.last_search_bytes = file_bytes;
        if trimmed.is_empty() {
            return;
        }
        let needle = trimmed.to_ascii_lowercase();
        let Some(ref path) = self.path else {
            return;
        };
        let Ok(file) = File::open(path) else {
            return;
        };
        let reader = BufReader::new(file);
        for (idx, line_res) in reader.lines().enumerate() {
            if let Ok(line) = line_res
                && line.to_ascii_lowercase().contains(&needle)
            {
                self.find_matches.push(idx);
            }
        }
    }

    /// Read the complete log file text from disk for "Copy all".
    #[must_use]
    pub fn read_all_text(&self) -> String {
        self.path
            .as_ref()
            .and_then(|p| fs::read_to_string(p).ok())
            .unwrap_or_default()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn virtualized_log_index_keeps_line_1_past_2500_lines_and_handles_partial_and_reset() {
        let dir = std::env::temp_dir();
        let path = dir.join("openqc_virtual_log_test.log");
        {
            let mut f = File::create(&path).expect("create temp log");
            for i in 1..=3500 {
                writeln!(f, "Line {i:04}: SCF Cycle data").expect("write line");
            }
            write!(f, "Partial last line without newline").expect("write partial");
        }

        let mut idx = FileLogIndex::default();
        idx.sync_file(&path);
        assert_eq!(idx.total_lines(), 3501);
        assert_eq!(idx.read_line_range(0, 1)[0], "Line 0001: SCF Cycle data");
        assert_eq!(
            idx.read_line_range(3499, 3501),
            vec![
                "Line 3500: SCF Cycle data".to_string(),
                "Partial last line without newline".to_string(),
            ]
        );

        idx.search_whole_file("Line 0001");
        assert_eq!(idx.find_matches, vec![0]);
        idx.search_whole_file("Line 3500");
        assert_eq!(idx.find_matches, vec![3499]);

        // Replace file with shorter content -> index must reset cleanly
        fs::write(&path, "Fresh log line 1\n").expect("rewrite log");
        idx.sync_file(&path);
        assert_eq!(idx.total_lines(), 1);
        assert_eq!(
            idx.read_line_range(0, 1),
            vec!["Fresh log line 1".to_string()]
        );
        let _ = fs::remove_file(&path);
    }
}
