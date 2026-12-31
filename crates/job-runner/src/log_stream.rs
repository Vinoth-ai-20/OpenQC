//! Append-only streaming `.log` writer and atomic checkpoint persistence.

use std::fs::{self, File, OpenOptions};
use std::io::{BufWriter, Write};
use std::path::Path;
use std::sync::mpsc::{self, SyncSender};
use std::thread::{self, JoinHandle};
use std::time::Duration;

use quantum_types::{EngineError, Result};

enum LogMsg {
    Line(String),
    Flush,
    Sync,
    Finish(mpsc::Sender<()>),
}

/// Bounded-channel append-only `.log` writer with per-cycle flush and per-step `fsync`.
pub struct StreamingLogWriter {
    tx: SyncSender<LogMsg>,
    handle: Option<JoinHandle<()>>,
}

/// Cloneable handle for sending heartbeat lines to a [`StreamingLogWriter`] from worker threads.
#[derive(Clone)]
pub struct LogLineSender {
    tx: SyncSender<LogMsg>,
}

impl LogLineSender {
    pub fn write_line(&self, line: impl Into<String>) {
        let _ = self.tx.try_send(LogMsg::Line(line.into()));
    }

    pub fn flush(&self) {
        let _ = self.tx.try_send(LogMsg::Flush);
    }
}

impl StreamingLogWriter {
    /// Return a cloneable handle suitable for `Send + Sync` heartbeat sinks.
    #[must_use]
    pub fn line_sender(&self) -> LogLineSender {
        LogLineSender {
            tx: self.tx.clone(),
        }
    }

    /// Open or truncate `path` at job start and spawn the dedicated writer thread.
    pub fn create(path: &Path, echo_stdout: bool) -> Result<Self> {
        if let Some(parent) = path.parent()
            && !parent.as_os_str().is_empty()
        {
            fs::create_dir_all(parent).map_err(|e| {
                EngineError::Io(format!(
                    "failed to create log directory {}: {e}",
                    parent.display()
                ))
            })?;
        }
        let file = OpenOptions::new()
            .create(true)
            .write(true)
            .truncate(true)
            .open(path)
            .map_err(|e| EngineError::Io(format!("failed to create {}: {e}", path.display())))?;

        let (tx, rx) = mpsc::sync_channel::<LogMsg>(1024);
        let handle = thread::Builder::new()
            .name("openqc-log-writer".into())
            .spawn(move || {
                let mut writer = BufWriter::new(file);
                while let Ok(msg) = rx.recv() {
                    match msg {
                        LogMsg::Line(line) => {
                            let _ = writeln!(writer, "{line}");
                            if echo_stdout {
                                println!("{line}");
                            }
                        }
                        LogMsg::Flush => {
                            let _ = writer.flush();
                        }
                        LogMsg::Sync => {
                            let _ = writer.flush();
                            let _ = writer.get_ref().sync_all();
                        }
                        LogMsg::Finish(ack) => {
                            let _ = writer.flush();
                            let _ = writer.get_ref().sync_all();
                            let _ = ack.send(());
                            break;
                        }
                    }
                }
            })
            .map_err(|e| EngineError::Io(format!("failed to spawn log writer thread: {e}")))?;

        Ok(Self {
            tx,
            handle: Some(handle),
        })
    }

    /// Write a single line (without trailing newline) to the stream.
    pub fn write_line(&self, line: impl Into<String>) {
        let _ = self.tx.send(LogMsg::Line(line.into()));
    }

    /// Write a multi-line block preserving each line cleanly.
    pub fn write_block(&self, block: &str) {
        for line in block.lines() {
            let _ = self.tx.send(LogMsg::Line(line.to_string()));
        }
    }

    /// Flush buffered log output to the OS page cache.
    pub fn flush(&self) {
        let _ = self.tx.send(LogMsg::Flush);
    }

    /// Flush and `fsync` (`sync_all`) to durable storage.
    pub fn fsync(&self) {
        let _ = self.tx.send(LogMsg::Sync);
    }

    /// Flush, `fsync`, and join the writer thread cleanly.
    pub fn finish(mut self) {
        let (ack_tx, ack_rx) = mpsc::channel();
        if self.tx.send(LogMsg::Finish(ack_tx)).is_ok() {
            let _ = ack_rx.recv_timeout(Duration::from_secs(3));
        }
        if let Some(h) = self.handle.take() {
            let _ = h.join();
        }
    }
}

impl Drop for StreamingLogWriter {
    fn drop(&mut self) {
        if let Some(h) = self.handle.take() {
            let (ack_tx, ack_rx) = mpsc::channel();
            if self.tx.send(LogMsg::Finish(ack_tx)).is_ok() {
                let _ = ack_rx.recv_timeout(Duration::from_secs(2));
            }
            let _ = h.join();
        }
    }
}

/// Write `bytes` to `target` atomically via a sibling `.tmp` file, `sync_all`, and `rename`
/// (with short Windows sharing-violation retries).
pub fn write_file_atomic(target: &Path, bytes: &[u8]) -> Result<()> {
    if let Some(parent) = target.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent).map_err(|e| {
            EngineError::Io(format!(
                "failed to create directory {}: {e}",
                parent.display()
            ))
        })?;
    }
    let tmp_name = format!(
        ".{}.tmp",
        target
            .file_name()
            .and_then(|n| n.to_str())
            .unwrap_or("openqc_ckpt")
    );
    let tmp_path = target.with_file_name(tmp_name);
    {
        let mut f = File::create(&tmp_path).map_err(|e| {
            EngineError::Io(format!(
                "failed to create temp file {}: {e}",
                tmp_path.display()
            ))
        })?;
        f.write_all(bytes).map_err(|e| {
            EngineError::Io(format!(
                "failed to write temp file {}: {e}",
                tmp_path.display()
            ))
        })?;
        f.sync_all().map_err(|e| {
            EngineError::Io(format!(
                "failed to sync temp file {}: {e}",
                tmp_path.display()
            ))
        })?;
    }
    let mut last_err = None;
    for attempt in 0..6 {
        match fs::rename(&tmp_path, target) {
            Ok(()) => return Ok(()),
            Err(e) => {
                last_err = Some(e);
                if attempt < 5 {
                    thread::sleep(Duration::from_millis(25 * (attempt + 1)));
                }
            }
        }
    }
    let err = last_err.expect("rename error recorded");
    Err(EngineError::Io(format!(
        "failed to atomically rename {} -> {}: {err}",
        tmp_path.display(),
        target.display()
    )))
}
