//! The staged solve's --pass and the columns of --dirs, on the solved state of 32 points at D = 4 moved to three nodes
use std::process::Command;

const STATE: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/d4_M32.rts");

fn run(args: &[&str]) -> (bool, String) {
    let r = Command::new(env!("CARGO_BIN_EXE_rtshoot"))
        .args(args)
        .output()
        .unwrap();
    (
        r.status.success(),
        String::from_utf8(r.stdout).unwrap() + &String::from_utf8(r.stderr).unwrap(),
    )
}

fn temp(name: &str) -> String {
    std::env::temp_dir()
        .join(format!("rtshoot_pass_{}_{name}.rts", std::process::id()))
        .to_str()
        .unwrap()
        .to_string()
}

/// a staged solve from the stored state moved to three nodes
fn staged(name: &str, args: &[&str]) -> (bool, String) {
    let (few, out) = (temp(&format!("{name}_few")), temp(&format!("{name}_out")));
    let (ok, text) = run(&["regrid", STATE, &few, "--nodes=0.15,0.4,0.7"]);
    assert!(ok, "{text}");
    let r = run(&[
        &[
            "newton",
            &few,
            &out,
            "--kt=20",
            "--kc=40",
            "--ks=40",
            "--plan_tol=1e-12",
            "--weak=100",
        ],
        args,
    ]
    .concat());
    for f in [few, out] {
        let _ = std::fs::remove_file(f);
    }
    r
}

#[test]
fn a_stage_that_would_stop_goes_on_with_pass() {
    // --leap ends the first stage after one whole step, without being done
    let stop = ["--cut=1e-2,1e-1", "--inner=1", "--leap=1"];
    let (ok, text) = staged("stop", &stop);
    assert!(
        !ok && text.contains("stage 1e-2 NOT done") && !text.contains("stage 1e-1"),
        "{text}"
    );
    let (_, text) = staged("pass", &[&stop[..], &["--pass=1e-9"]].concat());
    assert!(
        text.contains("stage 1e-2 passed on") && text.contains("stage 1e-1 "),
        "{text}"
    );
    // a step above the bound is not passed over
    let (ok, text) = staged("high", &[&stop[..], &["--pass=1e-15"]].concat());
    assert!(
        !ok && text.contains("stage 1e-2 NOT done") && !text.contains("stage 1e-1"),
        "{text}"
    );
    // the last cut has no next stage to hand over to
    let (ok, text) = staged(
        "last",
        &["--cut=1e-2", "--inner=1", "--leap=1", "--pass=1e-9"],
    );
    assert!(!ok && text.contains("stage 1e-2 NOT done"), "{text}");
}

/// the rows of a --dirs file: (left out, dconstraint)
fn dirs(name: &str, args: &[&str]) -> Vec<(bool, f64)> {
    let path = temp(&format!("{name}_dirs")).replace(".rts", ".csv");
    let (_, text) = staged(
        name,
        &[&["--cut=1e-2", "--iter=0", &format!("--dirs={path}")], args].concat(),
    );
    let csv = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}\n{text}"));
    let _ = std::fs::remove_file(&path);
    let mut rows = csv.lines();
    let col = rows
        .next()
        .unwrap()
        .split(',')
        .position(|c| c == "dconstraint")
        .unwrap();
    let left = |r: &str| r.split(',').nth(1).unwrap() == "1";
    rows.map(|r| (left(r), r.split(',').nth(col).unwrap().parse().unwrap()))
        .collect()
}

#[test]
fn the_constraints_change_along_a_direction_halves_with_the_step() {
    // the column is the change over the step: the change itself halves, so the ratio of the columns at h and h / 2 is 1
    let both = |args: &[&str]| -> Vec<f64> {
        let (a, b) = (
            dirs("a", &[&["--dstep=1e-10"], args].concat()),
            dirs("b", &[&["--dstep=5e-11"], args].concat()),
        );
        assert!(a.iter().any(|r| r.0) && a.len() == b.len());
        a.iter()
            .zip(&b)
            .filter(|(a, _)| a.0)
            .map(|(a, b)| (a.1 * 1e-10) / (b.1 * 5e-11))
            .collect()
    };
    let ratios = both(&[]);
    assert!(ratios.iter().all(|r| (r - 2.0).abs() < 0.05), "{ratios:?}");
    // the size of the constraint at the changed state, which does not change with the step
    let old = both(&["--mutate=dcon"]);
    assert!(old.iter().any(|r| (r - 1.0).abs() < 0.05), "{old:?}");
}
