use std::fs;
use std::process::ExitCode;

use validation_runner::{
    RowOutcome, load_matrix, render_readme_table, run_matrix, workspace_root, write_report_md,
};

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let include_slow = args.iter().any(|a| a == "--slow");
    let update_readme = args.iter().any(|a| a == "--update-readme");

    let root = workspace_root();
    let results = match run_matrix(include_slow) {
        Ok(r) => r,
        Err(e) => {
            eprintln!("validation-runner error: {e}");
            return ExitCode::FAILURE;
        }
    };
    if let Err(e) = write_report_md(&root, &results) {
        eprintln!("failed to write validation/report.md: {e}");
        return ExitCode::FAILURE;
    }

    if update_readme {
        let rows = load_matrix(&root.join("validation/matrix.toml")).expect("matrix");
        let table = render_readme_table(&rows);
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
