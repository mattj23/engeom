//! The hash map and hash set used throughout this crate.
//!
//! These are `hashbrown`'s containers with `foldhash::fast::FixedState` named as the hasher, which
//! makes iteration order a function of the keys alone rather than of a per-process random seed.
//!
//! The crate used to draw its hash containers from two places: `std::collections`, whose
//! `RandomState` is seeded per process, and parry's `utils::hashmap`, which already names
//! `FixedState`. Several call sites iterate a map or a set and build geometry from the order they
//! get, so which of the two a module happened to import decided whether its output was repeatable
//! between runs. Standardizing here removes that distinction, and removes the dependency on parry's
//! aliases ahead of the parry/glam migration.
//!
//! Naming the hasher is the point. `hashbrown`'s own `DefaultHashBuilder` wraps
//! `foldhash::fast::RandomState`, so a bare `hashbrown::HashMap` would have the same per-process
//! seeding as std's, and standardizing on it would have quietly cost the repeatability the
//! parry-sourced sites already had.
//!
//! `foldhash` documents `FixedState` as not recommended "unless you absolutely need determinism,"
//! because a fixed seed leaves a map open to collision attacks when an adversary chooses the keys.
//! That is a deliberate trade here: the keys are vertex indices, edge keys and voxel coordinates
//! derived from a mesh or raster the caller chose to open, not untrusted input arriving over a
//! network, and repeatable output is a correctness property this library does need. Anything in
//! engeom that ever does hash attacker-chosen keys should reach for std's `RandomState` directly
//! and say why.
//!
//! Note that repeatable iteration order is not *sorted* iteration order, and it is not a license to
//! depend on the order. Where the order of a result matters, sort it or use a `BTreeMap`; the fixed
//! seed only means a given input gives the same answer twice.

/// A hash map with a fixed-seed hasher. See the module documentation.
pub type HashMap<K, V> = hashbrown::HashMap<K, V, foldhash::fast::FixedState>;

/// A hash set with a fixed-seed hasher. See the module documentation.
pub type HashSet<K> = hashbrown::HashSet<K, foldhash::fast::FixedState>;

/// The entry API's view into a single `HashMap` slot, re-exported so call sites do not need to
/// name `hashbrown` directly.
pub use hashbrown::hash_map::Entry;
