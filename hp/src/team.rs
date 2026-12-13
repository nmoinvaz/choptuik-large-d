//! The horizon series' fork-join team: multishoot's `team`, its helpers' spin before they park from the
//! environment's HP_TEAM_SPIN_US (microseconds; multishoot's default, 300 us, without it).
pub use multishoot::team::{Slots, Team};

/// a horizon evaluation's team, when `HP_TEAM=1` makes one (`horizon_team`); None runs each phase as before
pub type TeamRef<'a> = Option<&'a std::cell::RefCell<Team>>;

/// a team of `helpers` threads beside the caller, spinning HP_TEAM_SPIN_US before they park
pub fn new_team(helpers: usize) -> Team {
    let spin = std::env::var("HP_TEAM_SPIN_US")
        .ok()
        .and_then(|v| v.parse().ok())
        .map_or(multishoot::team::SPIN, std::time::Duration::from_micros);
    Team::with_spin(helpers, spin)
}
