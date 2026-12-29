use std::fs;
use std::process::ExitCode;

use validation_runner::{
    RowOutcome, promote_known_mismatch_rows, render_readme_table, run_matrix_filtered,
    workspace_root, write_report_md,
};

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let include_slow = args.iter().any(|a| a == "--slow");
    let update_readme = args.iter().any(|a| a == "--update-readme");
    let promote = args.iter().any(|a| a == "--promote");
    let mut promote_note: Option<String> = None;
    let mut only_ids: Option<std::collections::HashSet<String>> = None;
    let mut i = 0;
    while i < args.len() {
        if args[i] == "--note" {
            if i + 1 >= args.len() {
                eprintln!("validation-runner error: --note requires a value");
                return ExitCode::FAILURE;
            }
            promote_note = Some(args[i + 1].clone());
            i += 2;
            continue;
        }
        if args[i] == "--only" {
            if i + 1 >= args.len() {
                eprintln!("validation-runner error: --only requires comma-separated row IDs");
                return ExitCode::FAILURE;
            }
            let set: std::collections::HashSet<String> = args[i + 1]
                .split(',')
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .map(ToOwned::to_owned)
                .collect();
            only_ids = Some(set);
            i += 2;
            continue;
        }
        i += 1;
    }
    if promote && promote_note.as_deref().is_none_or(|s| s.trim().is_empty()) {
        eprintln!("validation-runner error: --promote requires --note \"<text>\"");
        return ExitCode::FAILURE;
    }

    let root = workspace_root();
    let mut results = match run_matrix_filtered(include_slow, only_ids.as_ref()) {
        Ok(r) => r,
        Err(e) => {
            eprintln!("validation-runner error: {e}");
            return ExitCode::FAILURE;
        }
    };

    if promote {
        let note = promote_note.as_deref().unwrap_or_default();
        match promote_known_mismatch_rows(&root, &results, note) {
            Ok(n) => {
                println!("validation-runner: promoted {n} row(s) to validated");
                if n > 0 {
                    results = match run_matrix_filtered(include_slow, only_ids.as_ref()) {
                        Ok(r) => r,
                        Err(e) => {
                            eprintln!("validation-runner error after promote: {e}");
                            return ExitCode::FAILURE;
                        }
                    };
                }
            }
            Err(e) => {
                eprintln!("validation-runner promote error: {e}");
                return ExitCode::FAILURE;
            }
        }
    }
    if let Err(e) = write_report_md(&root, &results) {
        eprintln!("failed to write validation/report.md: {e}");
        return ExitCode::FAILURE;
    }

    if update_readme {
        let table = render_readme_table(&results);
        let readme_path = root.join("README.md");
        let readme = fs::read_to_string(&readme_path).expect("README.md");
        if let (Some(s), Some(e)) = (
            readme.find("<!-- VALIDATION_TABLE_START -->"),
            readme.find("<!-- VALIDATION_TABLE_END -->"),
        ) {
            let start = s + "<!-- VALIDATION_TABLE_START -->".len();
            let updated = format!("{}\n{table}{}", &readme[..start], &readme[e..]);
            fs::write(&readme_path, updated).expect("write README.md");
        }
    }

    let n_fail = results
        .iter()
        .filter(|r| r.outcome == RowOutcome::Fail)
        .count();
    let n_error = results
        .iter()
        .filter(|r| r.outcome == RowOutcome::Error)
        .count();
    let n_pending = results
        .iter()
        .filter(|r| r.outcome == RowOutcome::PendingReference)
        .count();
    let n_pass = results
        .iter()
        .filter(|r| r.outcome == RowOutcome::Pass)
        .count();
    println!(
        "validation-runner: {n_pass} passed, {n_fail} failed, {n_error} error, {n_pending} pending_ref"
    );
    if n_fail > 0 || n_error > 0 {
        ExitCode::FAILURE
    } else {
        ExitCode::SUCCESS
    }
}
