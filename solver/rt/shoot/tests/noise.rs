//! `newton --noise` on the solved state of 32 points at D = 4, every value moved by up to 1e-7
use std::process::Command;

const STATE: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/d4_M32.rts");
const DELTA: f64 = 3.445452402227819;

fn solve(name: &str, args: &[&str]) -> (bool, f64, String) {
    let at = |s: &str| std::env::temp_dir().join(format!("rtshoot_noise_{}_{name}_{s}.rts", std::process::id())).to_str().unwrap().to_string();
    let (start, out) = (at("start"), at("out"));
    let mut i = 0u32;
    let text: Vec<String> = std::fs::read_to_string(STATE)
        .unwrap()
        .lines()
        .map(|l| {
            let w: Vec<&str> = l.split(' ').collect();
            if w[0].len() != 16 || !w.iter().all(|v| v.len() == 16 && u64::from_str_radix(v, 16).is_ok()) {
                return l.to_string();
            }
            i += 1;
            let v = f64::from_bits(u64::from_str_radix(w[0], 16).unwrap()) + 1e-7 * (i as f64 * 1.7).sin();
            std::iter::once(format!("{:016x}", v.to_bits())).chain(w[1..].iter().map(|v| v.to_string())).collect::<Vec<_>>().join(" ")
        })
        .collect();
    assert!(i > 2000, "{i} values moved");
    std::fs::write(&start, text.join("\n") + "\n").unwrap();
    let r = Command::new(env!("CARGO_BIN_EXE_rtshoot")).args([&["newton", &start, &out], args].concat()).output().unwrap();
    let said = String::from_utf8(r.stdout).unwrap() + &String::from_utf8(r.stderr).unwrap();
    for f in [start, out] {
        let _ = std::fs::remove_file(f);
    }
    let delta = said.rsplit("Delta ").next().and_then(|v| v.split(' ').next()).and_then(|v| v.parse().ok()).unwrap_or(f64::NAN);
    (r.status.success(), delta, said)
}

#[test]
fn the_stages_bring_a_moved_state_back() {
    let (ok, delta, text) = solve("stages", &["--noise=1e-12,1e-16,1e-22", "--tau_c=1e-7", "--tol=1e-8"]);
    assert!(ok && (delta - DELTA).abs() < 1e-12, "{text}");
}

/// With an error of 1 the equations say nothing in the weak directions, and the constraint alone fixes them
#[test]
fn the_constraint_fixes_the_weak_directions() {
    let (ok, delta, text) = solve("constraint", &["--noise=1", "--tau_c=1e-7", "--tol=1e-8"]);
    assert!(ok && (delta - DELTA).abs() < 1e-9, "{text}");
}

#[test]
fn a_wrong_constraint_is_noticed() {
    let (_, delta, text) = solve("wrong", &["--noise=1", "--tau_c=1e-7", "--tol=1e-8", "--mutate=joint"]);
    assert!(!((delta - DELTA).abs() < 1e-9), "{text}");
}

/// At D = 4 no direction is below 1e-14, so --kick moves the start along the weakest one
#[test]
fn a_kicked_start_comes_back() {
    let (ok, delta, text) = solve("kick", &["--noise=1e-12,1e-16,1e-22", "--tau_c=1e-7", "--tol=1e-8", "--kick=1e-5"]);
    assert!(ok && text.contains("moved by 1e-5 along 1 directions") && (delta - DELTA).abs() < 1e-12, "{text}");
}

/// With neither the equations nor the constraint in the weak directions, the moved start stays
#[test]
fn an_unresolved_kick_stays() {
    let (_, delta, text) = solve("stays", &["--noise=1", "--tau_c=1e9", "--tol=1e-8", "--kick=1e-3"]);
    assert!(!((delta - DELTA).abs() < 1e-9), "{text}");
}

#[test]
fn the_f64_factors_give_the_same() {
    for (name, more) in [("fast", vec!["--kick=1e-5"]), ("fast_q", vec!["--prec=q", "--kt=60", "--plan_tol=1e-40"])] {
        let args = [&["--noise=1e-12,1e-16,1e-22", "--tau_c=1e-7", "--tol=1e-8", "--fast=1"], &more[..]].concat();
        let (ok, delta, text) = solve(name, &args);
        assert!(ok && (delta - DELTA).abs() < 1e-12, "{text}");
    }
}
