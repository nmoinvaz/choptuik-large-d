//! The program's verdicts on a solved state of 32 points at D = 4
use std::process::Command;

fn newton(args: &[&str]) -> (bool, String) {
    let state = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/d4_M32.rts");
    let out = std::env::temp_dir().join(format!("rtshoot_{}_{}.rts", std::process::id(), args.len()));
    let r = Command::new(env!("CARGO_BIN_EXE_rtshoot"))
        .args(["newton", state, out.to_str().unwrap()])
        .args(args)
        .output()
        .unwrap();
    let _ = std::fs::remove_file(&out);
    (r.status.success(), String::from_utf8(r.stdout).unwrap())
}

#[test]
fn a_solved_state_is_solved() {
    let (ok, text) = newton(&[]);
    assert!(ok, "{text}");
    assert!(text.contains("\nSOLVED D 4 Delta 3.4454524"), "{text}");
}

#[test]
fn a_large_constraint_is_a_false_root() {
    let (ok, text) = newton(&["--constraint=1e-20"]);
    assert!(!ok, "{text}");
    assert!(text.contains("a false root") && text.contains("NOT SOLVED"), "{text}");
}
