//! The program's verdicts on a solved state of 32 points at D = 4
use std::process::Command;

const STATE: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/d4_M32.rts");

fn run(args: &[&str]) -> (bool, String) {
    let r = Command::new(env!("CARGO_BIN_EXE_rtshoot")).args(args).output().unwrap();
    (r.status.success(), String::from_utf8(r.stdout).unwrap() + &String::from_utf8(r.stderr).unwrap())
}

fn temp(name: &str) -> String {
    std::env::temp_dir().join(format!("rtshoot_{}_{name}.rts", std::process::id())).to_str().unwrap().to_string()
}

fn newton(args: &[&str]) -> (bool, String) {
    let out = temp(&format!("newton{}", args.len()));
    let r = run(&[&["newton", STATE, &out], args].concat());
    let _ = std::fs::remove_file(&out);
    r
}

#[test]
fn a_solved_state_is_solved() {
    let (ok, text) = newton(&[]);
    assert!(ok, "{text}");
    assert!(text.contains("\nSOLVED D 4 Delta 3.4454524"), "{text}");
}

#[test]
fn a_large_constraint_is_not_solved() {
    let (ok, text) = newton(&["--constraint=1e-20"]);
    assert!(!ok, "{text}");
    assert!(text.contains("under-resolved or a false root") && text.contains("NOT SOLVED"), "{text}");
}

#[test]
fn end_nodes_too_far_in_are_named_and_moved() {
    let (far, near, out) = (temp("far"), temp("near"), temp("out"));
    let (ok, text) = run(&["regrid", STATE, &far, "--nodes=0.3,0.4,0.5,0.6,0.7,0.8"]);
    assert!(ok, "{text}");
    let (_, text) = run(&["newton", &far, &out, "--iter=0", "--jac=f64"]);
    assert!(text.contains("the end nodes are far in"), "{text}");
    let (ok, text) = run(&["regrid", &far, &near]);
    assert!(ok && !text.contains("nodes [0.3"), "{text}");
    let (_, text) = run(&["newton", &near, &out, "--iter=0", "--jac=f64"]);
    assert!(!text.contains("the end nodes are far in"), "{text}");
    for f in [far, near, out] {
        let _ = std::fs::remove_file(f);
    }
}

#[test]
fn the_growing_rate_at_d_4_is_that_of_48_points() {
    // the growing mode's vector; its file gives the rate 0.7, only a start
    let vector = concat!("--vectors=", env!("CARGO_MANIFEST_DIR"), "/tests/d4_M32_growing.bin");
    let off = |args: &[&str]| -> f64 {
        let (ok, text) = run(&[&["modes", STATE, vector], args].concat());
        assert!(ok, "{text}");
        let rate: f64 = text.split("best rate ").nth(1).unwrap().split(',').next().unwrap().parse().unwrap();
        (rate - 0.733179659683779).abs()
    };
    assert!(off(&[]) < 1e-12);
    assert!(off(&["--mutate=coef"]) > 1e-4);
}

#[test]
fn a_scan_with_too_coarse_a_plan_fails() {
    let (ok, text) = run(&["modes", STATE, "--scan=0.7,0.7,1", "--kt=8", "--plan_tol=1e-3"]);
    assert!(!ok && text.contains("NOT SETTLED") && text.contains("ratio"), "{text}");
    let (ok, text) = run(&["modes", STATE, "--scan=0.7,0.7,1", "--coarse=60,1e-38"]);
    assert!(!ok && text.contains("the two plans are the same"), "{text}");
}

#[test]
fn the_whole_matrix_gives_the_staircases_determinant() {
    let det = |args: &[&str]| -> String {
        let (ok, text) = run(&[&["modes", STATE, "--scan=0.7,0.7,1"], args].concat());
        assert!(ok, "{text}");
        text.split("ln|det| ").nth(1).unwrap().lines().next().unwrap().to_string()
    };
    let stairs = det(&[]);
    assert_eq!(stairs, det(&["--lu=dense"]));
    assert_ne!(stairs, det(&["--lu=dense", "--mutate=coef"]));
}

#[test]
fn a_state_in_w_solves_its_equations() {
    let w = temp("w");
    let (ok, text) = run(&["convert", STATE, &w, "--vars=W"]);
    assert!(ok, "{text}");
    let worst = |args: &[&str]| -> f64 {
        let (_, text) = run(&[&["resid", &w], args].concat());
        assert!(text.contains("Delta 3.4454524"), "{text}");
        text.split("max|F| ").nth(1).unwrap().split(';').next().unwrap().parse().unwrap()
    };
    assert!(worst(&[]) < 1e-28);
    assert!(worst(&["--mutate=wsrc"]) > 1e-3);
    assert!(worst(&["--mutate=eps"]) > 1e-3);
    let (ok, text) = run(&["walk", &temp("dir"), &w, "--to=3.9"]);
    assert!(!ok && text.contains("a state in W"), "{text}");
    let (ok, text) = run(&["modes", &w, "--scan=0.7,0.8,2"]);
    assert!(!ok && text.contains("a state in W"), "{text}");
    let _ = std::fs::remove_file(w);
}

/// Delta's first 18 digits after a solve on three nodes, from the stored state moved there, and what was printed
fn on_three_nodes(name: &str, args: &[&str]) -> (String, String) {
    let (few, out) = (temp(&format!("{name}_few")), temp(&format!("{name}_out")));
    let (ok, text) = run(&["regrid", STATE, &few, "--nodes=0.15,0.4,0.7"]);
    assert!(ok, "{text}");
    let (_, text) = run(&[&["newton", &few, &out, "--kt=20", "--kc=40", "--ks=40", "--plan_tol=1e-12"], args].concat());
    for f in [few, out] {
        let _ = std::fs::remove_file(f);
    }
    let line = text.split('\n').rfind(|l| l.contains("SOLVED")).unwrap_or_else(|| panic!("{text}"));
    (line.split("Delta 3").nth(1).unwrap()[..18].to_string(), text)
}

#[test]
fn a_cut_with_nothing_below_it_is_the_plain_solve() {
    let (plain, _) = on_three_nodes("plain", &["--jac=full"]);
    let (all, text) = on_three_nodes("all", &["--cut=1e-14", "--weak=4"]);
    assert!(all == plain && text.contains("\nSOLVED D 4 "), "{text}");
    let (inner, text) = on_three_nodes("inner", &["--cut=1e-14", "--weak=60", "--inner=1e-2"]);
    assert!(inner == plain, "{text}");
    let (without_mu, text) = on_three_nodes("strong", &["--cut=1e-14", "--weak=4", "--mutate=strong"]);
    assert!(without_mu != plain, "{text}");
    let (_, text) = on_three_nodes("some", &["--cut=1e-2", "--weak=60"]);
    assert!(text.contains("\nSOLVED (") && text.contains(" directions left out, up to s ") && text.contains(") D 4 "), "{text}");
    let count = |text: &str| text.split("SOLVED (").nth(1).unwrap().split(' ').next().unwrap().to_string();
    let (_, raised) = on_three_nodes("raised", &["--cut=1e-2,1e-1", "--weak=100"]);
    assert!(raised.contains("stage 1e-1 done") && count(&raised) == count(&text), "{raised}");
}

#[test]
fn every_harmonic_is_the_plain_solve() {
    let (plain, _) = on_three_nodes("plain_h", &["--jac=full"]);
    let (all, text) = on_three_nodes("harm16", &["--harm=16"]);
    assert!(all == plain, "{text}");
    let (few, text) = on_three_nodes("harm8", &["--harm=8"]);
    assert!(few != plain, "{text}");
}
