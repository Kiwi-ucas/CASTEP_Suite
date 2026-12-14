//! PES-on-surface visualization: fixed-radius sphere (mode 7), the
//! radial-stationary migration surface (mode 8), and its RAW variant
//! (mode 9) for topology measurement.
//!
//! Mode 7 (sphere): user picks a center (cube atom or custom fractional
//! coords) and a radius in Å. Every mesh vertex samples the cube field
//! trilinearly (periodic wrap) and is colored by energy (jet, per-vertex
//! colors via `Mesh::ATTRIBUTE_COLOR` — Bevy's pbr shader replaces
//! base_color with vertex color, alpha included).
//!
//! Mode 8 (migration): for every cage-center atom (auto-detected: an atom
//! with ≥6 Li within 3.0 Å), walk radial energy profiles along each
//! direction. The FIRST radial MINIMUM forms the cage shell — the migration
//! surface. Shells are made hole-free (spike suppression without rejection,
//! gap interpolation, pole merging) and are WELDED across cages where the
//! window bulges near-touch (~0.3 Å), so adjacent cages' shells merge into
//! one connected surface — the inter-cage migration path.
//!
//! Mode 9 (raw migration): the same construction WITHOUT the hole-filling
//! steps (no first-minimum fallback, no 4-neighbour gap interpolation, no
//! e_cap radius fallback). Holes are kept, so the mesh's Euler
//! characteristic χ = V − E + F is the true value of the unadorned
//! migration surface (a closed sphere is χ=2; each window opening removes
//! one from χ). See `MeshTopology` and `migration_surface_mesh_raw`.

use bevy::prelude::*;
use bevy::render::mesh::{Indices, PrimitiveTopology};
use bevy::render::render_asset::RenderAssetUsages;
use crate::cube_reader::CubeData;
use crate::crystal::Lattice;
use crate::IsoMaterial;
use super::pes::jet_rgb;

/// Trilinear sample of the cubic (n)³ field at fractional coords with
/// periodic wrap. Returns None when any corner is NaN (hole point).
pub fn sample_trilinear(field: &[f32], n: usize, frac: Vec3) -> Option<f32> {
    let f = frac - frac.floor();            // wrap to [0,1)
    let g = f * (n - 1) as f32;             // grid coords in [0, n-1]
    let i0f = g.floor();
    let w = g - i0f;                        // fractional weights
    let i0 = i0f.as_uvec3() % UVec3::splat(n as u32);
    let i1 = (i0f + Vec3::ONE).as_uvec3() % UVec3::splat(n as u32);
    let at = |ix: u32, iy: u32, iz: u32| {
        field[(iz as usize * n + iy as usize) * n + ix as usize] as f32
    };
    let c000 = at(i0.x, i0.y, i0.z);
    let c100 = at(i1.x, i0.y, i0.z);
    let c010 = at(i0.x, i1.y, i0.z);
    let c110 = at(i1.x, i1.y, i0.z);
    let c001 = at(i0.x, i0.y, i1.z);
    let c101 = at(i1.x, i0.y, i1.z);
    let c011 = at(i0.x, i1.y, i1.z);
    let c111 = at(i1.x, i1.y, i1.z);
    let corners = [c000, c100, c010, c110, c001, c101, c011, c111];
    if !corners.iter().all(|v| v.is_finite()) { return None; }
    let wx = w.x; let wy = w.y; let wz = w.z;
    let x0 = c000 * (1.0 - wx) + c100 * wx;
    let x1 = c010 * (1.0 - wx) + c110 * wx;
    let y0 = x0 * (1.0 - wy) + x1 * wy;
    let x2 = c001 * (1.0 - wx) + c101 * wx;
    let x3 = c011 * (1.0 - wx) + c111 * wx;
    let y1 = x2 * (1.0 - wy) + x3 * wy;
    Some(y0 * (1.0 - wz) + y1 * wz)
}

/// Cartesian → fractional via the inverse lattice matrix.
fn cart_to_frac(inv: &[Vec3; 3], pos: Vec3) -> Vec3 {
    Lattice::apply_inverse(inv, pos)
}

fn jet_f32(t: f32) -> [f32; 3] {
    let (r, g, b) = jet_rgb(t);
    [r as f32 / 255.0, g as f32 / 255.0, b as f32 / 255.0]
}

/// Direction vector of the UV-sphere grid (theta rows, phi cols).
fn sphere_dir(it: usize, ip: usize, nt: usize, np: usize) -> Vec3 {
    let theta = std::f32::consts::PI * it as f32 / nt as f32;
    let phi = std::f32::consts::TAU * ip as f32 / np as f32;
    Vec3::new(theta.sin() * phi.cos(), theta.sin() * phi.sin(), theta.cos())
}

// ─────────────────────────────────────────────────────────────────────────
// Mode 7: fixed-radius sphere section
// ─────────────────────────────────────────────────────────────────────────

/// Build a UV sphere of radius `radius` (Å) centered at `center_frac`
/// (fractional), colored by the trilinearly sampled energy (jet, vertex
/// colors). NaN samples (holes) get a neutral gray — visible "no data".
pub fn sphere_section_mesh(
    field: &[f32], n: usize, lattice: &Lattice,
    center_frac: Vec3, radius: f32,
    color_min: f32, color_max: f32, material: IsoMaterial,
) -> Mesh {
    const NT: usize = 48;
    const NP: usize = 96;
    let vecs = lattice.to_vectors();
    let inv = lattice.inverse_vectors();
    let center_cart = center_frac.x * vecs[0] + center_frac.y * vecs[1] + center_frac.z * vecs[2];
    let range = (color_max - color_min).max(1e-6);
    let alpha = material.alpha();

    let nv = (NT + 1) * NP;
    let mut positions: Vec<[f32; 3]> = Vec::with_capacity(nv);
    let mut normals: Vec<[f32; 3]> = Vec::with_capacity(nv);
    let mut colors: Vec<[f32; 4]> = Vec::with_capacity(nv);
    for it in 0..=NT {
        for ip in 0..NP {
            let dir = sphere_dir(it, ip, NT, NP);
            let pos = center_cart + dir * radius;
            let frac = cart_to_frac(&inv, pos);
            let e = sample_trilinear(field, n, frac);
            let rgb = match e {
                Some(e) => jet_f32(((e - color_min) / range).clamp(0.0, 1.0)),
                None => [0.30, 0.30, 0.30],   // NaN hole → neutral gray
            };
            positions.push([pos.x, pos.y, pos.z]);
            normals.push([dir.x, dir.y, dir.z]);
            colors.push([rgb[0], rgb[1], rgb[2], alpha]);
        }
    }
    let mut indices: Vec<u32> = Vec::with_capacity(NT * NP * 6);
    for it in 0..NT {
        for ip in 0..NP {
            let a = (it * NP + ip) as u32;
            let b = (it * NP + (ip + 1) % NP) as u32;
            let c = ((it + 1) * NP + (ip + 1) % NP) as u32;
            let d = ((it + 1) * NP + ip) as u32;
            indices.extend_from_slice(&[a, b, c, a, c, d]);
        }
    }

    let mut mesh = Mesh::new(PrimitiveTopology::TriangleList, RenderAssetUsages::RENDER_WORLD);
    mesh.insert_attribute(Mesh::ATTRIBUTE_POSITION, positions);
    mesh.insert_attribute(Mesh::ATTRIBUTE_NORMAL, normals);
    mesh.insert_attribute(Mesh::ATTRIBUTE_COLOR, colors);
    mesh.insert_indices(Indices::U32(indices));
    mesh
}

// ─────────────────────────────────────────────────────────────────────────
// Mode 8: radial-stationary migration surface (cage shells, welded across
// the inter-cage window bulges)
// ─────────────────────────────────────────────────────────────────────────

/// Auto-detect cage centers: atoms with ≥6 Li neighbors within 3.0 Å
/// (periodic distance). Returns fractional coordinates.
pub fn detect_cage_centers(cube: &CubeData) -> Vec<Vec3> {
    let lattice = cube.to_lattice();
    let vecs = lattice.to_vectors();
    let inv = lattice.inverse_vectors();
    let mut centers = Vec::new();
    for (i, a) in cube.atoms.iter().enumerate() {
        if a.z != 16 { continue; }          // S candidates
        let frac_s = cart_to_frac(&inv, Vec3::new(a.x, a.y, a.z_coord));
        let mut n_li = 0usize;
        for b in cube.atoms.iter() {
            if b.z != 3 { continue; }       // Li
            let frac_l = cart_to_frac(&inv, Vec3::new(b.x, b.y, b.z_coord));
            let mut df = frac_l - frac_s;
            df -= df.round();               // periodic wrap
            let d = (df.x * vecs[0] + df.y * vecs[1] + df.z * vecs[2]).length();
            if d < 3.0 { n_li += 1; }
        }
        if n_li >= 6 {
            let mut f = frac_s;
            f -= f.floor();
            centers.push(f);
        }
        let _ = i;
    }
    centers
}

// ─────────────────────────────────────────────────────────────────────────
// Global vertex welding — adjacent cages' shells near-touch at the shared
// window bulges (~0.3 Å apart). Welding MERGES the near-coincident vertices
// into shared ones, so the two bulges connect into one continuous migration
// surface between cages.
// ─────────────────────────────────────────────────────────────────────────

/// Merge distance: adjacent shells at a window bulge are within a few tenths
/// of an Ångstrom of each other. Below this, two vertices become one.
/// Real-position (same image) welding, so it can be raised generously without
/// the periodic-image stretch the user saw as lines through the cell.
const WELD_TOL: f32 = 0.6;
/// Spatial-hash cell size for the weld lookup (fine enough that only the 27
/// neighbor cells need checking).
const WELD_CELL: f32 = 0.15;

/// Push a vertex, or reuse an existing one from a DIFFERENT cage within
/// WELD_TOL. Returns the global vertex index. Same-cage vertices never weld
/// (the direction grid spacing ~0.16 Å is < WELD_TOL, so welding intra-cage
/// would collapse a shell to points). Cross-cage welding connects the
/// near-touching window bulges of adjacent shells.
///
/// The distance is measured in REAL cartesian space (no periodic folding):
/// welding must only merge vertices that genuinely coincide in the rendered
/// cell. Folding the coordinates first makes two vertices that are the same
/// PHYSICAL point but different periodic IMAGES (e.g. one at cart 0.05, the
/// other at cart 10.33) weld, and then the re-used vertex sits 10 Å from the
/// welder's neighbours — a triangle stretched across the whole cell (the
/// "lines through the cell" the user saw). Real-position welding connects
/// the in-cell windows (both cages reach the saddle in the same image) and
/// leaves the cell-face wraps separate, exactly like v0.3.3.
fn weld_or_push(
    pos: Vec3, normal: Vec3, color: [f32; 4], cage: usize,
    positions: &mut Vec<[f32; 3]>, normals: &mut Vec<[f32; 3]>, colors: &mut Vec<[f32; 4]>,
    vertex_cage: &mut Vec<usize>,
    hash: &mut std::collections::HashMap<(i32, i32, i32), Vec<(usize, Vec3, usize)>>,
    cross_pairs: &mut std::collections::HashSet<(usize, usize)>,
    stats: &mut (usize, usize),
) -> usize {
    let key = (
        (pos.x / WELD_CELL).floor() as i32,
        (pos.y / WELD_CELL).floor() as i32,
        (pos.z / WELD_CELL).floor() as i32,
    );
    for dx in -1i32..=1 {
        for dy in -1i32..=1 {
            for dz in -1i32..=1 {
                if let Some(bucket) = hash.get(&(key.0 + dx, key.1 + dy, key.2 + dz)) {
                    for (vi, q, c) in bucket {
                        // Cross-cage weld (real positions only).
                        if *c != cage && (*q - pos).length() < WELD_TOL {
                            cross_pairs.insert(((*c).min(cage), (*c).max(cage)));
                            stats.1 += 1;
                            return *vi;
                        }
                    }
                }
            }
        }
    }
    stats.0 += 1;
    let vi = positions.len();
    positions.push([pos.x, pos.y, pos.z]);
    normals.push([normal.x, normal.y, normal.z]);
    colors.push(color);
    vertex_cage.push(cage);
    hash.entry(key).or_default().push((vi, pos, cage));
    vi
}

// ─────────────────────────────────────────────────────────────────────────
// Radial-profile scan core (pure, unit-testable) + hole classification.
//
// Hole taxonomy used by the selective fill policy (mode 9):
//   ① NanVoid  — a NaN (atom-overlap) void hides the well; no extremum on
//      the valid data. Filled: 4-neighbour interpolation (geometric
//      continuation across the narrow forbidden band).
//   ② AboveCap — a stable well EXISTS but above `e_cap`. Filled: emitted
//      at its true radius (high-energy but real stable position).
//   ③ Opening  — no stable position on COMPLETE data (no extremum ≥
//      SHELL_R_MIN): the cage does not confine Li in that direction —
//      an open channel (migration exit). KEPT as a hole; its boundary
//      loops are the migration openings.
// ─────────────────────────────────────────────────────────────────────────

/// Prominence gate (opt 2): a shell minimum must be deeper than this.
const MIN_DEPTH: f32 = 0.01;        // eV
/// Depth-check window (± steps of 0.05 Å).
const DEPTH_STEPS: usize = 3;

/// Result of scanning one radial direction for shell candidates.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ProfileScan {
    /// Shell radius: first local minimum with r ≥ SHELL_R_MIN and
    /// E ≤ e_cap (prominence-gated when the caller passes `true` —
    /// opt 2, mode 8 only).
    pub shell: Option<(f32, f32)>,       // (r_star, e_star)
    /// First local minimum (r ≥ SHELL_R_MIN, E ≤ e_cap) regardless of
    /// prominence — the mode-8 hole-free fallback.
    pub first_min_r: Option<f32>,
    /// First local minimum with r ≥ SHELL_R_MIN at ANY energy — an
    /// above-cap well (②).
    pub first_any_min_r: Option<f32>,
    /// Number of NaN samples in the profile (① detector).
    pub n_nan: u32,
}

/// Why a direction has no shell radius — the selective-fill decision.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DirClass {
    /// Has a shell minimum (≤ e_cap) — the surface carries this direction.
    Shelled,
    /// ② a stable well exists above e_cap — filled at its true radius.
    AboveCap,
    /// ① a NaN void hides the well — filled by 4-neighbour interpolation.
    NanVoid,
    /// ③ no stable position on complete data (open channel) — KEPT as a
    /// hole; its boundary loops are the cage's migration openings.
    Opening,
}

impl DirClass {
    pub fn from_scan(s: &ProfileScan) -> Self {
        if s.shell.is_some() {
            DirClass::Shelled
        } else if s.first_any_min_r.is_some() {
            DirClass::AboveCap   // a well exists, just above the cap
        } else if s.n_nan > 0 {
            DirClass::NanVoid    // the missing well is behind a NaN void
        } else {
            DirClass::Opening    // complete data, no minimum → open channel
        }
    }
}

/// Extremum scan of one radial profile (the pure core shared by all modes).
///
/// `sm` is the profile to scan (raw in mode 9; opt-1 moving-average in
/// mode 8 — `None` samples break the run and restart the state).
/// `apply_prominence` gates the shell candidate on opt 2's depth window.
/// Slope-sign threshold 1e-5 so flat extrema are still detected.
pub(crate) fn scan_profile(
    sm: &[Option<f32>],
    r_min: f32, r_step: f32,
    shell_r_min: f32, e_cap: f32,
    apply_prominence: bool,
) -> ProfileScan {
    let n_r = sm.len();
    let mut prev: Option<(f32, f32)> = None;   // (r, E) previous sample
    let mut prev2: Option<(f32, f32)> = None;  // (r, E) two samples back
    let mut scan = ProfileScan {
        shell: None,
        first_min_r: None,
        first_any_min_r: None,
        n_nan: sm.iter().filter(|e| e.is_none()).count() as u32,
    };
    for i in 0..n_r {
        let r = r_min + i as f32 * r_step;
        let e = sm[i];
        if let (Some(pp), Some(p), Some(ev)) = (prev2, prev, e) {
            let de_prev = p.1 - pp.1;
            let de_cur = ev - p.1;
            let s_prev = if de_prev > 1e-5 { 1 } else if de_prev < -1e-5 { -1 } else { 0 };
            let s_cur = if de_cur > 1e-5 { 1 } else if de_cur < -1e-5 { -1 } else { 0 };
            if s_prev != 0 && s_cur != 0 && s_prev != s_cur {
                // Extremum between pp and r (parabolic refinement)
                let denom = pp.1 - 2.0 * p.1 + ev;
                let r_star = if denom.abs() > 1e-9 {
                    p.0 + 0.5 * r_step * (pp.1 - ev) / denom
                } else { p.0 };
                let e_star = p.1 + (r_star - p.0) / r_step * 0.5 * (ev - pp.1);
                let is_min = s_prev < 0;   // − → + = minimum
                if is_min && r_star >= shell_r_min {
                    if scan.first_any_min_r.is_none() {
                        scan.first_any_min_r = Some(r_star);
                    }
                    if e_star <= e_cap {
                        if scan.first_min_r.is_none() {
                            scan.first_min_r = Some(r_star);
                        }
                        // First-only: the shell is the FIRST accepted minimum
                        // (later minima belong to deeper basins).
                        if scan.shell.is_none() {
                            if apply_prominence {
                                // Prominence (opt 2): window max − min over
                                // ±DEPTH_STEPS must be ≥ MIN_DEPTH — rejects
                                // spurious shallow minima (shell spikes).
                                // (No `continue` here: skipping the prev
                                // update would leave stale profile state and
                                // shift later extremum positions.)
                                let lo = i.saturating_sub(DEPTH_STEPS);
                                let hi = (i + DEPTH_STEPS).min(n_r - 1);
                                let mut w_max = f32::NEG_INFINITY;
                                let mut w_ok = true;
                                for j in lo..=hi {
                                    match sm[j] {
                                        Some(v) => w_max = w_max.max(v),
                                        None => { w_ok = false; break; }
                                    }
                                }
                                if w_ok && w_max - e_star >= MIN_DEPTH {
                                    scan.shell = Some((r_star, e_star));
                                }
                            } else {
                                scan.shell = Some((r_star, e_star));
                            }
                        }
                    }
                }
            }
        }
        if e.is_none() {
            prev = None; prev2 = None;   // NaN gap — restart the profile
        } else {
            prev2 = prev;
            prev = Some((r, e.unwrap()));
        }
    }
    scan
}

/// Hole classification for the selective-fill policy (mode 9): which
/// directions get filled (①/②) and which stay open (③).
pub(crate) fn classify_direction(scan: &ProfileScan) -> DirClass {
    DirClass::from_scan(scan)
}

/// What to do with directions that have no shell radius.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HolePolicy {
    /// Mode 8: fill EVERYTHING — first-valid-minimum fallback, 4-neighbour
    /// gap interpolation, and the pre-smoothing e_cap radius fallback.
    /// The surface is closed (χ = 2 per cage component).
    FillAll,
    /// Mode 9: selective fill — ① (NaN voids) filled by interpolation,
    /// ② (above-cap wells) filled at their true radius, ③ (open
    /// channels / no stable position on complete data) KEPT as holes so
    /// the emitted mesh's χ is the unadorned value.
    KeepOpenings,
}

/// Build the merged migration surface (mode 8, hole-free). Per cage, the
/// first prominent radial minimum (cage shell) forms the surface,
/// energy-capped at `e_cap` (cube values are E−E_min, so this is a
/// relative energy).
///
/// HOLE-FREE GUARANTEE: the full pipeline (opt 1 pre-smoothing, opt 2
/// prominence, opt 3 Laplacian) is run, and every step that would leave a
/// hole is compensated — prominence only picks WHICH minimum (a rejected one
/// falls back to the first valid minimum), a smoothed radius that crosses
/// above e_cap falls back to the pre-smoothing radius, remaining gaps are
/// interpolated from the grid neighbours, and coincident pole vertices are
/// merged (with degenerate triangles dropped). Adjacent cages' shells
/// near-touch at the window bulges (~0.3 Å apart) and are WELDED
/// (real-position) into one connected surface — the inter-cage migration
/// path.
///
/// Returns None when no cage center yields any valid surface point.
pub fn migration_surface_mesh(
    field: &[f32], n: usize, lattice: &Lattice,
    centers: &[Vec3],
    e_cap: f32, show_shell: bool,
    color_min: f32, color_max: f32, material: IsoMaterial,
) -> Option<Mesh> {
    migration_surface_mesh_impl(
        field, n, lattice, centers,
        e_cap, show_shell, color_min, color_max, material,
        /* fill_policy */ HolePolicy::FillAll,
        /* apply_opts */ true,
        "mode8",
    )
}

/// Build the RAW migration surface (mode 9) for topology measurement.
///
/// The surface-decoration pipeline is disabled (`apply_opts = false`):
/// no opt 1 (extremum detection on the UNsmoothed profile), no opt 2
/// (the shell is the first local minimum of the raw profile), no opt 3
/// (unsmoothed radii emitted).
///
/// Hole handling is SELECTIVE (`HolePolicy::KeepOpenings`) — the physical
/// reading of the surface:
///   - ① NaN-void directions (a 1 Å atom-overlap void hides the well)
///     are FILLED by 4-neighbour interpolation (geometric continuation);
///   - ② above-cap wells (a stable position exists, just above `e_cap`)
///     are FILLED at their true radius;
///   - ③ open-channel directions (no stable position on complete data —
///     the cage does not confine Li there) are KEPT as holes: these are
///     the migration openings, and the mesh's χ is the unadorned value.
///
/// ③ boundary loops are marked BRIGHT RED on the vertex colors (view +
/// PLY export), distinguishing them from the filled ①/② regions.
/// Cross-cage welding, pole merging and degenerate-triangle dropping are
/// UNCHANGED (genuine geometry, not decoration).
///
/// Returns the mesh plus its `MeshTopology` (χ = V − E + F, boundary
/// analysis). A closed cage shell is a sphere (χ = 2); each kept ③
/// opening lowers χ by 1, so χ reveals the opening count. Returns None
/// when no cage center yields any valid surface point.
pub fn migration_surface_mesh_raw(
    field: &[f32], n: usize, lattice: &Lattice,
    centers: &[Vec3],
    e_cap: f32, show_shell: bool,
    color_min: f32, color_max: f32, material: IsoMaterial,
) -> Option<(Mesh, MeshTopology)> {
    let mut mesh = migration_surface_mesh_impl(
        field, n, lattice, centers,
        e_cap, show_shell, color_min, color_max, material,
        /* fill_policy */ HolePolicy::KeepOpenings,
        /* apply_opts */ false,
        "mode9",
    )?;
    let topo = MeshTopology::from_mesh(&mesh);
    // Distinguish the ③ openings: tint their boundary vertices red
    // (①/② were filled, so every remaining boundary loop is a ③ opening).
    mark_opening_boundary_red(&mut mesh, material.alpha());
    Some((mesh, topo))
}

/// Tint the vertices on the mesh's boundary loops (③ openings)
/// CRIMSON, so the kept holes are visually distinct from the filled ①/②
/// regions (viewer + PLY export). No-op when the mesh has no boundary.
///
/// Crimson `[1,0,0.4]` rather than pure red `[1,0,0]`: the jet colormap's
/// hot end IS pure red (high-energy vertices are `[1,0,0]`), so a pure-red
/// marker would be indistinguishable from the surface body. Crimson sits
/// in no jet range (jet never mixes r>0.9 with b>0.25) and still reads as
/// "red" — it is the boundary-highlight convention.
fn mark_opening_boundary_red(mesh: &mut Mesh, alpha: f32) {
    const CRIMSON: [f32; 3] = [1.0, 0.0, 0.4];
    use bevy::render::mesh::Indices;
    let Some(Indices::U32(tris)) = mesh.indices() else { return };
    let mut edge_faces: std::collections::HashMap<(u32, u32), u32> =
        std::collections::HashMap::new();
    for ch in tris.chunks_exact(3) {
        let (a, b, c) = (ch[0], ch[1], ch[2]);
        for (u, v) in [(a, b), (b, c), (c, a)] {
            if u == v { continue; }
            let key = if u < v { (u, v) } else { (v, u) };
            *edge_faces.entry(key).or_insert(0) += 1;
        }
    }
    let mut bverts: std::collections::HashSet<u32> = std::collections::HashSet::new();
    for (&(u, v), &c) in edge_faces.iter() {
        if c == 1 {
            bverts.insert(u);
            bverts.insert(v);
        }
    }
    if bverts.is_empty() { return; }
    if let Some(vals) = mesh.attribute_mut(Mesh::ATTRIBUTE_COLOR) {
        if let bevy::render::mesh::VertexAttributeValues::Float32x4(colors) = vals {
            for &vi in &bverts {
                if let Some(c) = colors.get_mut(vi as usize) {
                    *c = [CRIMSON[0], CRIMSON[1], CRIMSON[2], alpha];
                }
            }
        }
    }
}

/// Combinatorial topology of a triangle mesh (the 2-CW complex after
/// vertex welding): Euler characteristic and boundary analysis.
///
/// `chi = n_vertices − n_edges + n_faces`, where edges/faces are counted
/// UNIQUE (welded vertices share one index; duplicated triangles are not
/// re-emitted). `n_boundary_edges` are edges incident to exactly one face;
/// `n_boundary_components` is the number of closed boundary loops (cycles
/// of boundary edges) — for orientable surfaces `χ = 2 − 2g − b` with
/// `b = n_boundary_components` and genus `g = (2 − b − χ)/2`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MeshTopology {
    pub n_vertices: usize,
    pub n_edges: usize,
    pub n_faces: usize,
    pub chi: i32,
    pub n_boundary_edges: usize,
    pub n_boundary_components: usize,
}

impl MeshTopology {
    /// Compute topology from a built Bevy `Mesh` (POSITION + U32 indices).
    /// Missing attributes or indices → zeroed topology.
    pub fn from_mesh(mesh: &Mesh) -> Self {
        let positions = mesh.attribute(Mesh::ATTRIBUTE_POSITION);
        let indices = mesh.indices();
        let n_vertices = positions
            .and_then(|a| {
                if let bevy::render::mesh::VertexAttributeValues::Float32x3(v) = a {
                    Some(v.len())
                } else {
                    None
                }
            })
            .unwrap_or(0);
        let tris: Vec<[u32; 3]> = indices
            .and_then(|ix| match ix {
                bevy::render::mesh::Indices::U32(v) => Some(v),
                _ => None,
            })
            .map(|v| v.chunks_exact(3).map(|c| [c[0], c[1], c[2]]).collect())
            .unwrap_or_default();

        // Unique undirected edges with their incident-face count.
        let mut edge_faces: std::collections::HashMap<(u32, u32), u32> =
            std::collections::HashMap::new();
        for [a, b, c] in &tris {
            for (u, v) in [(*a, *b), (*b, *c), (*c, *a)] {
                if u == v { continue; }   // degenerate side — no edge
                let key = if u < v { (u, v) } else { (v, u) };
                *edge_faces.entry(key).or_insert(0) += 1;
            }
        }
        let n_faces = tris.len();
        let n_edges = edge_faces.len();
        let chi = i32::try_from(n_vertices).unwrap_or(i32::MAX)
            - i32::try_from(n_edges).unwrap_or(i32::MAX)
            + i32::try_from(n_faces).unwrap_or(i32::MAX);
        let n_boundary_edges = edge_faces
            .values()
            .filter(|&&c| c == 1)
            .count();

        // Boundary components: connected components of the boundary-edge
        // subgraph (each closed loop of a manifold boundary = 1 component).
        let boundary: Vec<(u32, u32)> = edge_faces
            .iter()
            .filter(|(_, c)| **c == 1)
            .map(|(k, _)| (k.0, k.1))
            .collect();
        let mut adj: std::collections::HashMap<u32, Vec<u32>> =
            std::collections::HashMap::new();
        for (u, v) in &boundary {
            adj.entry(*u).or_default().push(*v);
            adj.entry(*v).or_default().push(*u);
        }
        let mut seen: std::collections::HashSet<u32> = std::collections::HashSet::new();
        let mut components = 0usize;
        for s in adj.keys() {
            if seen.contains(s) { continue; }
            components += 1;
            let mut stack = vec![*s];
            while let Some(v) = stack.pop() {
                if !seen.insert(v) { continue; }
                if let Some(ns) = adj.get(&v) {
                    stack.extend_from_slice(ns);
                }
            }
        }

        Self {
            n_vertices,
            n_edges,
            n_faces,
            chi,
            n_boundary_edges,
            n_boundary_components: components,
        }
    }
}

/// Core builder shared by all modes.
///
/// `fill_policy` selects the hole handling: `FillAll` (mode 8 — first-
/// minimum fallback + 4-neighbour interpolation + pre-smoothing e_cap
/// fallback: a closed surface) or `KeepOpenings` (mode 9 — fill ① NaN
/// voids by interpolation and ② above-cap wells at their true radius,
/// keep ③ open-channel directions empty so the mesh's χ is the
/// unadorned value).
///
/// `apply_opts` selects the spike-suppression pipeline: opt 1 (profile
/// moving average), opt 2 (prominence gate), opt 3 (Laplacian). Mode 8
/// runs it; mode 9 skips it (raw first-minimum surface).
fn migration_surface_mesh_impl(
    field: &[f32], n: usize, lattice: &Lattice,
    centers: &[Vec3],
    e_cap: f32, show_shell: bool,
    color_min: f32, color_max: f32, material: IsoMaterial,
    fill_policy: HolePolicy,
    apply_opts: bool,
    diag_tag: &str,
) -> Option<Mesh> {
    const NT: usize = 48;
    const NP: usize = 96;
    const R_MIN: f32 = 0.60;
    const R_MAX: f32 = 4.00;
    const R_STEP: f32 = 0.05;
    const SHELL_R_MIN: f32 = 0.75;   // ignore minima inside the S-core repulsion
    // Radial pre-smoothing (opt 1): moving average before extremum detection.
    const SMOOTH_WINDOW: usize = 5;   // window (odd); NaN breaks the run
    // Shell-radius Laplacian smoothing (opt 3): removes directional jumps.
    const SMOOTH_ITERS: usize = 3;    // iterations (φ wraps, θ clamps at poles)

    let n_r = 1 + ((R_MAX - R_MIN) / R_STEP).round() as usize;
    let half_w = SMOOTH_WINDOW / 2;

    let vecs = lattice.to_vectors();
    let inv = lattice.inverse_vectors();
    let range = (color_max - color_min).max(1e-6);
    let alpha = material.alpha();

    let mut positions: Vec<[f32; 3]> = Vec::new();
    let mut normals: Vec<[f32; 3]> = Vec::new();
    let mut colors: Vec<[f32; 4]> = Vec::new();
    let mut indices: Vec<u32> = Vec::new();
    // Creator cage of each vertex — used to suppress duplicate quads: a shell
    // quad whose four vertices were ALL created by another cage (welded, so
    // that cage already renders the merged window region) is not emitted.
    let mut vertex_cage: Vec<usize> = Vec::new();

    // Global weld hash (cross-cage shared vertices) + weld counters.
    let mut weld_hash: std::collections::HashMap<(i32, i32, i32), Vec<(usize, Vec3, usize)>> =
        std::collections::HashMap::new();
    let mut weld_stats: (usize, usize) = (0, 0);   // (new, welded)
    // Distinct cage pairs sharing at least one welded vertex — direct measure
    // of inter-cage connectivity via the shared window.
    let mut cross_pairs: std::collections::HashSet<(usize, usize)> =
        std::collections::HashSet::new();
    let mut n_shell_dirs = 0usize;
    // Mode 9 hole classification counts (all cages): how many directions
    // fall into ① (NaN void, filled), ② (above-cap well, filled), ③
    // (opening, kept as a hole).
    let (mut n_nan_void, mut n_above_cap, mut n_opening) = (0usize, 0usize, 0usize);
    // Quads skipped because all four vertices came from another cage (a
    // fully-welded duplicate region) — the window merge de-duplication.
    let mut n_suppressed = 0usize;
    // Duplicate-face removal (belt-and-suspenders on top of quad suppression).
    let mut seen_tris: std::collections::HashSet<(u32, u32, u32)> =
        std::collections::HashSet::new();

    for (cage_idx, &center_frac) in centers.iter().enumerate() {
        let center_cart = center_frac.x * vecs[0] + center_frac.y * vecs[1] + center_frac.z * vecs[2];
        let mut shell_valid = vec![false; (NT + 1) * NP];
        let mut shell_vert: Vec<Option<usize>> = vec![None; (NT + 1) * NP];
        // Prominence-validated shell radius (opt 2), Laplacian-smoothed (opt 3),
        // then emitted.
        let mut r_shell: Vec<Option<f32>> = vec![None; (NT + 1) * NP];
        // First valid minimum radius per direction — the fallback for opt-2
        // holes, so prominence picks WHICH minimum but never creates a hole.
        let mut first_min_r: Vec<Option<f32>> = vec![None; (NT + 1) * NP];

        // Hole classification per direction (mode 9 selective fill):
        // ①/② get filled, ③ stays open. Mode 8 ignores this.
        let mut dir_class: Vec<DirClass> = vec![DirClass::Opening; (NT + 1) * NP];
        let keep_openings = matches!(fill_policy, HolePolicy::KeepOpenings);

        // ── radial scan (pure core `scan_profile`): shell = first
        // (prominence-gated when apply_opts) local minimum ≤ e_cap, plus
        // first-minimum / NaN bookkeeping for the hole classification. ──
        for it in 0..=NT {
            for ip in 0..NP {
                let dir = sphere_dir(it, ip, NT, NP);
                let idx = it * NP + ip;
                // 1) Sample the full radial profile, then 2) moving-average
                //    smooth it (NaN breaks the run) before extremum detection
                //    (opt 1). Mode 9 (apply_opts=false) scans the raw profile.
                let mut profile = Vec::with_capacity(n_r);
                for i in 0..n_r {
                    let r = R_MIN + i as f32 * R_STEP;
                    let pos = center_cart + dir * r;
                    let frac = cart_to_frac(&inv, pos);
                    profile.push(sample_trilinear(field, n, frac));
                }
                let sm: Vec<Option<f32>> = if apply_opts {
                    let mut sm = vec![None; n_r];
                    for i in 0..n_r {
                        if profile[i].is_none() { continue; }
                        let lo = i.saturating_sub(half_w);
                        let hi = (i + half_w).min(n_r - 1);
                        let (mut sum, mut cnt) = (0.0f32, 0u32);
                        for j in lo..=hi {
                            if let Some(v) = profile[j] { sum += v; cnt += 1; }
                        }
                        if cnt > 0 { sm[i] = Some(sum / cnt as f32); }
                    }
                    sm
                } else {
                    profile
                };
                let scan = scan_profile(&sm, R_MIN, R_STEP, SHELL_R_MIN, e_cap, apply_opts);
                if let Some((r, _)) = scan.shell {
                    if show_shell { r_shell[idx] = Some(r); }   // emitted after smoothing
                }
                match fill_policy {
                    HolePolicy::FillAll => {
                        // First valid minimum radius — the fallback for opt-2
                        // holes, so prominence picks WHICH minimum but never
                        // creates a hole.
                        first_min_r[idx] = scan.first_min_r;
                    }
                    HolePolicy::KeepOpenings => {
                        dir_class[idx] = classify_direction(&scan);
                        // ② above-cap well: fill at its true radius NOW,
                        // before the ① interpolation pass (it can serve as a
                        // neighbour source).
                        if matches!(dir_class[idx], DirClass::AboveCap) {
                            if let Some(r) = scan.first_any_min_r {
                                r_shell[idx] = Some(r);
                            }
                        }
                    }
                }
            }
        }

        if keep_openings {
            for c in &dir_class {
                match c {
                    DirClass::NanVoid => n_nan_void += 1,
                    DirClass::AboveCap => n_above_cap += 1,
                    DirClass::Opening => n_opening += 1,
                    DirClass::Shelled => {}
                }
            }
        }

        match fill_policy {
            HolePolicy::FillAll => {
                // Mode 8 hole-free guarantee: where prominence rejected the
                // shell, fall back to the first valid minimum. Then
                // interpolate ANY remaining gaps (monotonic / NaN directions)
                // from the 4 grid neighbours so the shell closes into a
                // sphere (χ=2) instead of a holey surface.
                for i in 0..(NT + 1) * NP {
                    if r_shell[i].is_none() { r_shell[i] = first_min_r[i]; }
                }
                for _ in 0..4 {
                    let mut changed = false;
                    let mut next = r_shell.clone();
                    for it in 0..=NT {
                        for ip in 0..NP {
                            let i0 = it * NP + ip;
                            if next[i0].is_some() { continue; }
                            let ipm = (ip + NP - 1) % NP;
                            let ipp = (ip + 1) % NP;
                            let (mut sum, mut cnt) = (0.0f32, 0u32);
                            if it > 0 { if let Some(r) = r_shell[(it - 1) * NP + ip] { sum += r; cnt += 1; } }
                            if it < NT { if let Some(r) = r_shell[(it + 1) * NP + ip] { sum += r; cnt += 1; } }
                            if let Some(r) = r_shell[it * NP + ipm] { sum += r; cnt += 1; }
                            if let Some(r) = r_shell[it * NP + ipp] { sum += r; cnt += 1; }
                            if cnt >= 2 { next[i0] = Some(sum / cnt as f32); changed = true; }
                        }
                    }
                    r_shell = next;
                    if !changed { break; }
                }
            }
            HolePolicy::KeepOpenings => {
                // Mode 9 selective fill: only ① (NaN void) directions are
                // interpolated — the ② fill already happened in the scan
                // loop, and ③ (openings) STAY empty so the mesh keeps its
                // unadorned holes.
                for _ in 0..4 {
                    let mut changed = false;
                    let mut next = r_shell.clone();
                    for it in 0..=NT {
                        for ip in 0..NP {
                            let i0 = it * NP + ip;
                            if next[i0].is_some() { continue; }
                            if !matches!(dir_class[i0], DirClass::NanVoid) { continue; }
                            let ipm = (ip + NP - 1) % NP;
                            let ipp = (ip + 1) % NP;
                            let (mut sum, mut cnt) = (0.0f32, 0u32);
                            if it > 0 { if let Some(r) = r_shell[(it - 1) * NP + ip] { sum += r; cnt += 1; } }
                            if it < NT { if let Some(r) = r_shell[(it + 1) * NP + ip] { sum += r; cnt += 1; } }
                            if let Some(r) = r_shell[it * NP + ipm] { sum += r; cnt += 1; }
                            if let Some(r) = r_shell[it * NP + ipp] { sum += r; cnt += 1; }
                            if cnt >= 2 { next[i0] = Some(sum / cnt as f32); changed = true; }
                        }
                    }
                    r_shell = next;
                    if !changed { break; }
                }
            }
        }

        // Opt 3: Laplacian smoothing of the shell radius field (NaN-aware,
        // φ wraps, θ clamps at the poles) — removes directional jumps that
        // read as spikes on the mesh — then emit shell vertices with energy
        // re-sampled at the smoothed radius (keep the e_cap cutoff).
        // Mode 9 (apply_opts=false): no Laplacian — emit the raw per-direction
        // radii as scanned.
        if show_shell {
            let r_orig = r_shell.clone();   // pre-smoothing radii, for the clamp
            let mut r_field = r_shell;
            if apply_opts {
                for _ in 0..SMOOTH_ITERS {
                    let mut next = vec![None; (NT + 1) * NP];
                    for it in 0..=NT {
                        for ip in 0..NP {
                            let i0 = it * NP + ip;
                            let Some(r) = r_field[i0] else { continue };
                            let (mut sum, mut cnt) = (r, 1);
                            let ipm = (ip + NP - 1) % NP;
                            let ipp = (ip + 1) % NP;
                            if let Some(v) = r_field[it * NP + ipm] { sum += v; cnt += 1; }
                            if let Some(v) = r_field[it * NP + ipp] { sum += v; cnt += 1; }
                            if it > 0 { if let Some(v) = r_field[(it - 1) * NP + ip] { sum += v; cnt += 1; } }
                            if it < NT { if let Some(v) = r_field[(it + 1) * NP + ip] { sum += v; cnt += 1; } }
                            next[i0] = Some(sum / cnt as f32);
                        }
                    }
                    r_field = next;
                }
            }
            for it in 0..=NT {
                for ip in 0..NP {
                    let i0 = it * NP + ip;
                    let Some(r) = r_field[i0] else { continue };
                    let dir = sphere_dir(it, ip, NT, NP);
                    let frac = cart_to_frac(&inv, center_cart + dir * r);
                    let e = sample_trilinear(field, n, frac);
                    match fill_policy {
                        HolePolicy::FillAll => {
                            // Filled + smoothed mode (mode 8): opt 3 must
                            // never create a hole — if the smoothed radius's
                            // energy crosses above e_cap (or lands on a NaN
                            // hole), fall back to the pre-smoothing radius
                            // (which is ≤ e_cap) instead of dropping the
                            // point.
                            let (r_use, e_use) = match e {
                                Some(e) if e <= e_cap => (r, Some(e)),
                                _ => {
                                    let ro = r_orig[i0].unwrap_or(r);
                                    (ro, sample_trilinear(field, n, cart_to_frac(&inv, center_cart + dir * ro)))
                                }
                            };
                            if let Some(e) = e_use {
                                if e <= e_cap {
                                    shell_valid[i0] = true;
                                    let rgb = jet_f32(((e - color_min) / range).clamp(0.0, 1.0));
                                    let pos = center_cart + dir * r_use;
                                    shell_vert[i0] = Some(weld_or_push(
                                        pos, dir, [rgb[0], rgb[1], rgb[2], alpha], cage_idx,
                                        &mut positions, &mut normals, &mut colors,
                                        &mut vertex_cage, &mut weld_hash, &mut cross_pairs, &mut weld_stats));
                                }
                            }
                        }
                        HolePolicy::KeepOpenings => {
                            // Mode 9: ② high-energy wells are included by
                            // design (no cap gate on the fill). A NaN
                            // resample (an interpolated ① radius landing in a
                            // void) is emitted with neutral gray — "geometry
                            // filled, energy unknown" — instead of being
                            // dropped, so the remaining boundary loops are
                            // EXACTLY the ③ openings (marked red below).
                            let rgb = match e {
                                Some(e) => jet_f32(((e - color_min) / range).clamp(0.0, 1.0)),
                                // neutral gray: "geometry filled, energy unknown"
                                None => [0.5, 0.5, 0.5],
                            };
                            shell_valid[i0] = true;
                            let pos = center_cart + dir * r;
                            shell_vert[i0] = Some(weld_or_push(
                                pos, dir, [rgb[0], rgb[1], rgb[2], alpha], cage_idx,
                                &mut positions, &mut normals, &mut colors,
                                &mut vertex_cage, &mut weld_hash, &mut cross_pairs, &mut weld_stats));
                        }
                    }
                }
            }
        }

        // Merge the coincident pole vertices (θ=0 and θ=NT: every φ maps to
        // the same direction → the same position) into a single index, so the
        // shell closes into a true sphere (χ=2) instead of a cylinder with a
        // degenerate fan of zero-area triangles at each pole.
        let verts = &mut shell_vert;
        for pole_it in [0usize, NT] {
            let pole_idx = (0..NP).find_map(|ip| verts[pole_it * NP + ip]);
            if let Some(vi) = pole_idx {
                for ip in 0..NP {
                    if verts[pole_it * NP + ip].is_some() {
                        verts[pole_it * NP + ip] = Some(vi);
                    }
                }
            }
        }

        // Triangulate quads. A quad whose four vertices were ALL created by
        // other cages is SKIPPED — it is a fully-welded duplicate region that
        // the owning cage already renders, so the merged window keeps one
        // clean surface instead of two cross-hatched sheets. Missing corners →
        // holes.
        let mut push_sheet = |valid: &[bool], vert: &[Option<usize>], indices: &mut Vec<u32>| {
            for it in 0..NT {
                for ip in 0..NP {
                    let a = it * NP + ip;
                    let b = it * NP + (ip + 1) % NP;
                    let c = (it + 1) * NP + (ip + 1) % NP;
                    let d = (it + 1) * NP + ip;
                    if valid[a] && valid[b] && valid[c] && valid[d] {
                        let (va, vb, vc, vd) = (vert[a].unwrap() as u32, vert[b].unwrap() as u32,
                                                vert[c].unwrap() as u32, vert[d].unwrap() as u32);
                        if ![va, vb, vc, vd].iter().any(|&v| vertex_cage[v as usize] == cage_idx) {
                            n_suppressed += 1;   // fully welded — the owning cage renders it
                            continue;
                        }
                        let sorted = |x: u32, y: u32, z: u32| {
                            let mut t = [x, y, z]; t.sort(); (t[0], t[1], t[2])
                        };
                        // Drop degenerate triangles (two coincident verts, e.g.
                        // the pole fans after merging) — they're zero-area.
                        if va != vb && vb != vc && va != vc && seen_tris.insert(sorted(va, vb, vc)) {
                            indices.extend_from_slice(&[va, vb, vc]);
                        }
                        if va != vc && vc != vd && va != vd && seen_tris.insert(sorted(va, vc, vd)) {
                            indices.extend_from_slice(&[va, vc, vd]);
                        }
                    }
                }
            }
        };
        n_shell_dirs += shell_valid.iter().filter(|&&v| v).count();
        push_sheet(&shell_valid, &shell_vert, &mut indices);
    }

    eprintln!(
        "[{}] cages={} verts={} tris={} shell_dirs={} weld=new{} merged{} pairs={} suppressed={} fill={:?} opts={} [nan={} above={} opening={}]",
        diag_tag,
        centers.len(), positions.len(), indices.len() / 3,
        n_shell_dirs, weld_stats.0, weld_stats.1, cross_pairs.len(), n_suppressed,
        fill_policy, apply_opts, n_nan_void, n_above_cap, n_opening);

    if positions.is_empty() { return None; }
    let mut mesh = Mesh::new(PrimitiveTopology::TriangleList, RenderAssetUsages::RENDER_WORLD);
    mesh.insert_attribute(Mesh::ATTRIBUTE_POSITION, positions);
    mesh.insert_attribute(Mesh::ATTRIBUTE_NORMAL, normals);
    mesh.insert_attribute(Mesh::ATTRIBUTE_COLOR, colors);
    mesh.insert_indices(Indices::U32(indices));
    Some(mesh)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn test_cube() -> CubeData {
        crate::cube_reader::parse_cube("/tmp/sphere_test.cube")
            .expect("synthetic cube must parse")
    }

    fn colors_of(mesh: &Mesh) -> &Vec<[f32; 4]> {
        match mesh.attribute(Mesh::ATTRIBUTE_COLOR).unwrap() {
            bevy::render::mesh::VertexAttributeValues::Float32x4(v) => v,
            other => panic!("unexpected color format: {:?}", other),
        }
    }

    /// Synthetic 4-cage Li-conductor cube (no file dependency):
    ///
    /// - 6 Å cubic cell, 13³ grid (0.5 Å spacing);
    /// - 8 S atoms (Z=16) at the 4b cage centers {0.25,0.75}³·6 Å;
    /// - 8 Li atoms (Z=3) at the cage-window sites {0,0.5}³·6 Å;
    /// - energy field: baseline 0.5 eV
    ///   + S-core repulsion  0.8·exp(−d_S²/0.25)
    ///   − Li-site wells     0.5·exp(−d_Li²/0.36)   (minima at the Li sites,
    ///     r = √3/4·6 = 2.60 Å from each cage center ≥ SHELL_R_MIN).
    ///
    /// `nan_box` NaNs the 3³ block of grid cells around the center Li well
    /// (3,3,3) Å — modelling a Fortran-side atom-overlap hole under one cage's
    /// (1,1,1) well direction.
    fn make_cage_cube(nan_box: bool) -> CubeData {
        const N: usize = 13;
        const A: f32 = 6.0;
        let s_sites: [[f32; 3]; 8] = [
            [1.5, 1.5, 1.5], [4.5, 1.5, 1.5], [1.5, 4.5, 1.5], [4.5, 4.5, 1.5],
            [1.5, 1.5, 4.5], [4.5, 1.5, 4.5], [1.5, 4.5, 4.5], [4.5, 4.5, 4.5],
        ];
        let li_sites: [[f32; 3]; 8] = [
            [0.0, 0.0, 0.0], [3.0, 0.0, 0.0], [0.0, 3.0, 0.0], [3.0, 3.0, 0.0],
            [0.0, 0.0, 3.0], [3.0, 0.0, 3.0], [0.0, 3.0, 3.0], [3.0, 3.0, 3.0],
        ];

        let mut atoms: Vec<crate::cube_reader::CubeAtom> = Vec::new();
        for s in &s_sites {
            atoms.push(crate::cube_reader::CubeAtom { z: 16, x: s[0], y: s[1], z_coord: s[2] });
        }
        for l in &li_sites {
            atoms.push(crate::cube_reader::CubeAtom { z: 3, x: l[0], y: l[1], z_coord: l[2] });
        }

        let dv = A / (N - 1) as f32; // 0.5 Å
        let d2 = |p: [f32; 3], q: &[f32; 3]| {
            let dx = p[0] - q[0]; let dy = p[1] - q[1]; let dz = p[2] - q[2];
            dx * dx + dy * dy + dz * dz
        };
        let mut field: Vec<f32> = Vec::with_capacity(N * N * N);
        for iz in 0..N {
            for iy in 0..N {
                for ix in 0..N {
                    let p = [ix as f32 * dv, iy as f32 * dv, iz as f32 * dv];
                    let mut e = 0.5f32;
                    for s in &s_sites { e += 0.8 * (-d2(p, s) / 0.25).exp(); }
                    for l in &li_sites { e -= 0.5 * (-d2(p, l) / 0.36).exp(); }
                    if nan_box
                        && (2.4..=3.6).contains(&p[0])
                        && (2.4..=3.6).contains(&p[1])
                        && (2.4..=3.6).contains(&p[2])
                    {
                        e = f32::NAN;
                    }
                    field.push(e);
                }
            }
        }

        CubeData {
            nx: N, ny: N, nz: N,
            origin: [0.0; 3],
            voxel_vecs: [[dv as f64, 0.0, 0.0], [0.0, dv as f64, 0.0], [0.0, 0.0, dv as f64]],
            atoms,
            field,
            metadata: String::new(),
            description: String::new(),
            pes_meta: None,
        }
    }

    /// Mode 9 (selective fill: ①/② filled, ③ kept; opt 1/2/3 off) keeps
    /// the ③ openings that mode 8 (FillAll) closes: the mode-9 surface
    /// has boundary loops (b > 0) and its V/E/F counts — hence its χ —
    /// differ from the filled build's.
    #[test]
    fn raw_keeps_holes() {
        let cube = make_cage_cube(false);
        let lattice = cube.to_lattice();
        let centers = detect_cage_centers(&cube);
        // 8 S cage sites, each with ≥ 6 Li within 3 Å → 8 centers.
        assert_eq!(centers.len(), 8, "expected 8 cage centers, got {}", centers.len());

        let filled = migration_surface_mesh(
            &cube.field, cube.nx, &lattice, &centers,
            3.0, true, 0.0, 0.5, IsoMaterial::Opaque,
        ).expect("filled shell");
        let ftopo = MeshTopology::from_mesh(&filled);

        let (raw, rtopo) = migration_surface_mesh_raw(
            &cube.field, cube.nx, &lattice, &centers,
            3.0, true, 0.0, 0.5, IsoMaterial::Opaque,
        ).expect("raw shell");

        // Mode 9: ③ open-channel directions (no stable site on complete
        // data) stay empty → genuine holes in the emitted mesh (their
        // boundary loops are marked red). ①/② are filled, so every
        // boundary loop is a ③ opening.
        assert!(rtopo.n_boundary_components > 0, "raw shell must keep holes (b={})", rtopo.n_boundary_components);
        assert!(raw.count_vertices() > 1000, "raw shell unexpectedly small: {} verts", raw.count_vertices());

        // Mode 9 fills ①/② but keeps ③; the filled mode-8 build closes
        // everything. On this synthetic cube there are no ①/② directions
        // (no NaN, no above-cap wells — all wells sit under e_cap=3.0),
        // so the selective fill is a no-op and the mode-9 surface is the
        // same as the pure-keep build: filled χ=25 b=401 V=25483 vs
        // mode9 χ=211 b=181 V=20605 (the filled surface's many boundary
        // loops come from e_cap clipping + degenerate-triangle dropping
        // of the interpolated slivers). The two surfaces are
        // topologically different — that is the point of mode 9.
        assert!(
            raw.count_vertices() < filled.count_vertices(),
            "raw ({} verts) must emit fewer vertices than filled ({} verts)",
            raw.count_vertices(), filled.count_vertices()
        );
        assert_ne!(
            rtopo.chi, ftopo.chi,
            "raw χ ({}) must differ from filled χ ({})", rtopo.chi, ftopo.chi
        );
        assert_ne!(
            rtopo.n_boundary_components, ftopo.n_boundary_components,
            "raw b ({}) must differ from filled b ({})",
            rtopo.n_boundary_components, ftopo.n_boundary_components
        );
    }

    /// A NaN overlap box under a cage well (Fortran-side hole) must
    /// strictly change the mode-9 surface's topology. A NaN box at the
    /// cell centre sits on the cage-window link well (r ≈ 2.6 Å from the
    /// two opposing cage centres), reclassifying ~1518 directions from
    /// ③ openings to ① NaN voids — which mode 9 FILLS by 4-neighbour
    /// interpolation. Mode 8 interpolates every gap, scattering its
    /// boundary loops instead.
    /// (Deterministic synthetic values: mode9 plain χ=211 b=181 V=20605
    /// → NaN χ=223 b=170 V=20235; the ① fill closes most of the NaN'd
    /// holes → b drops, χ rises slightly. Mode-8 builds: χ 25 → 148,
    /// b 401 → 336, V 25483 → 24901 — the interpolation scatters
    /// boundary loops.)
    /// Note: without opt 1 the unsmoothed profile wiggles create many
    /// spurious shallow minima → a spiky shell with many small boundary
    /// loops (b = 181 on this synthetic cube); on smooth real data the
    /// mode-9 surface should read cleaner.
    #[test]
    fn raw_chi_senses_nan_box() {
        let plain = make_cage_cube(false);
        let nan = make_cage_cube(true);
        let lattice = plain.to_lattice();
        let cp = detect_cage_centers(&plain);
        let cn = detect_cage_centers(&nan);

        let build = |cube: &CubeData, centers: &Vec<Vec3>, fill: bool|
            -> (Mesh, MeshTopology) {
                if fill {
                    let m = migration_surface_mesh(
                        &cube.field, cube.nx, &lattice, centers,
                        3.0, true, 0.0, 0.5, IsoMaterial::Opaque,
                    ).unwrap();
                    let t = MeshTopology::from_mesh(&m);
                    (m, t)
                } else {
                    migration_surface_mesh_raw(
                        &cube.field, cube.nx, &lattice, centers,
                        3.0, true, 0.0, 0.5, IsoMaterial::Opaque,
                    ).unwrap()
                }
            };

        let (_rp, tp) = build(&plain, &cp, false);
        let (_rn, tn) = build(&nan, &cn, false);

        // Both mode-9 surfaces keep their ③ openings (b > 0) even after
        // the ① fill.
        assert!(tp.n_boundary_components > 0, "plain mode9 must keep holes");
        assert!(tn.n_boundary_components > 0, "NaN mode9 must keep holes");

        // The mode-9 χ must record the reclassified directions
        // (unadorned topology: ① filled, ③ kept).
        assert_ne!(
            tn.chi, tp.chi,
            "raw χ must change under the NaN box: {} → {}", tp.chi, tn.chi
        );

        // Raw emission (mode 9): the NaN'd directions are filled as ①,
        // but the interpolated radii weld slightly differently and some
        // directions fail to fill → fewer vertices on the NaN build.
        assert!(
            _rn.count_vertices() < _rp.count_vertices(),
            "mode9 NaN ({} verts) must emit fewer vertices than plain ({} verts)",
            _rn.count_vertices(), _rp.count_vertices()
        );
    }

    /// Deterministic hand-built meshes (no file dependency): verify the
    /// χ = V − E + F counting, boundary-edge and boundary-loop detection.
    #[test]
    fn topology_from_handbuilt_meshes() {
        let mut cube = Mesh::new(
            PrimitiveTopology::TriangleList, RenderAssetUsages::RENDER_WORLD);
        cube.insert_attribute(Mesh::ATTRIBUTE_POSITION,
            bevy::render::mesh::VertexAttributeValues::Float32x3(vec![
                [0.,0.,0.],[1.,0.,0.],[1.,1.,0.],[0.,1.,0.],
                [0.,0.,1.],[1.,0.,1.],[1.,1.,1.],[0.,1.,1.]]));
        cube.insert_indices(bevy::render::mesh::Indices::U32(vec![
            0,1,2, 0,2,3,   // bottom
            4,5,6, 4,6,7,   // top
            0,1,5, 0,5,4,   // sides
            1,2,6, 1,6,5,
            2,3,7, 2,7,6,
            3,0,4, 3,4,7]));
        let ct = MeshTopology::from_mesh(&cube);
        assert_eq!(ct.n_vertices, 8);
        assert_eq!(ct.n_edges, 18, "12 cube edges + 6 face diagonals");
        assert_eq!(ct.n_faces, 12);
        assert_eq!(ct.chi, 2, "closed cube must have χ = 2");
        assert_eq!(ct.n_boundary_edges, 0);
        assert_eq!(ct.n_boundary_components, 0, "closed cube has no boundary");

        // Open quad (topological disk): V=4 E=5 F=2 → χ=1, one boundary loop.
        let mut disk = Mesh::new(
            PrimitiveTopology::TriangleList, RenderAssetUsages::RENDER_WORLD);
        disk.insert_attribute(Mesh::ATTRIBUTE_POSITION,
            bevy::render::mesh::VertexAttributeValues::Float32x3(vec![
                [0.,0.,0.],[1.,0.,0.],[1.,1.,0.],[0.,1.,0.]]));
        disk.insert_indices(bevy::render::mesh::Indices::U32(vec![0,1,2, 0,2,3]));
        let dt = MeshTopology::from_mesh(&disk);
        assert_eq!(dt.n_vertices, 4);
        assert_eq!(dt.n_edges, 5);
        assert_eq!(dt.n_faces, 2);
        assert_eq!(dt.chi, 1, "open disk must have χ = 1");
        assert_eq!(dt.n_boundary_edges, 4);
        assert_eq!(dt.n_boundary_components, 1, "disk has one boundary loop");
    }

    /// Mode 9 red marking: the ③ boundary vertices of the emitted mesh are
    /// tinted crimson (see `mark_opening_boundary_red` — crimson, not pure
    /// red, because the jet colormap's hot end is pure red). The marked set
    /// must EXACTLY match the mesh's boundary vertices (edges in one
    /// triangle).
    #[test]
    fn raw_red_marks_opening_boundary() {
        let cube = make_cage_cube(false);
        let lattice = cube.to_lattice();
        let centers = detect_cage_centers(&cube);
        let (mesh, topo) = migration_surface_mesh_raw(
            &cube.field, cube.nx, &lattice, &centers,
            3.0, true, 0.0, 0.5, IsoMaterial::Opaque,
        ).expect("mode-9 shell");
        assert!(topo.n_boundary_components > 0, "need a boundary to mark");

        let Some(Indices::U32(tris)) = mesh.indices() else { panic!("no u32 indices") };
        let mut edge_faces: std::collections::HashMap<(u32, u32), u32> =
            std::collections::HashMap::new();
        for ch in tris.chunks_exact(3) {
            for (u, v) in [(ch[0], ch[1]), (ch[1], ch[2]), (ch[2], ch[0])] {
                if u == v { continue; }
                let key = if u < v { (u, v) } else { (v, u) };
                *edge_faces.entry(key).or_insert(0) += 1;
            }
        }
        let mut boundary: std::collections::BTreeSet<u32> = std::collections::BTreeSet::new();
        for (&(u, v), &c) in edge_faces.iter() {
            if c == 1 { boundary.insert(u); boundary.insert(v); }
        }

        let vals = mesh.attribute(Mesh::ATTRIBUTE_COLOR)
            .expect("mesh has vertex colors");
        let colors = match vals {
            bevy::render::mesh::VertexAttributeValues::Float32x4(v) => v,
            _ => panic!("expected Float32x4 colors"),
        };
        let mut red: std::collections::BTreeSet<u32> = std::collections::BTreeSet::new();
        for (i, c) in colors.iter().enumerate() {
            // Crimson marker: r>0.9, g<0.1, b>0.25 (outside the jet range,
            // where b>0.25 never co-occurs with r>0.9).
            if c[0] > 0.9 && c[1] < 0.1 && c[2] > 0.25 { red.insert(i as u32); }
        }
        assert_eq!(red, boundary, "red set must equal the boundary vertices");
        assert!(!red.is_empty(), "mode-9 ③ boundary must be marked red");
    }

    /// Auto-detection must find the four 4b cage-center S atoms.
    #[test]
    fn detects_cage_centers() {
        let cube = test_cube();
        let centers = detect_cage_centers(&cube);
        assert_eq!(centers.len(), 4, "expected 4 cage centers, got {}", centers.len());
        // All centers must be 4b-type: coordinates 0.25/0.75 (float tolerance)
        for c in &centers {
            let on_quarter = (c.x - 0.25).abs() < 1e-3 || (c.x - 0.75).abs() < 1e-3;
            assert!(on_quarter, "unexpected center x: {}", c.x);
        }
    }

    /// Mode 7: sphere at the C1–C2 midpoint (0.5,0.5,0.25) r=2.4 Å — passes
    /// through the C1 well (blue) and the barrier side (red); the NaN box on
    /// its surface renders neutral gray.
    #[test]
    fn sphere_section_colors() {
        let cube = test_cube();
        let lattice = cube.to_lattice();
        let mesh = sphere_section_mesh(
            &cube.field, cube.nx, &lattice,
            Vec3::new(0.5, 0.5, 0.25), 2.4,
            0.0, 0.5, IsoMaterial::Opaque,
        );
        assert_eq!(mesh.count_vertices(), (48 + 1) * 96, "UV sphere vertex count");
        let colors = colors_of(&mesh);
        let max_r = colors.iter().map(|c| c[0]).fold(0.0f32, f32::max);
        let max_b = colors.iter().map(|c| c[2]).fold(0.0f32, f32::max);
        assert!(max_r >= 0.45, "no high-energy (red) vertices, max_r={}", max_r);
        assert!(max_b >= 0.45, "no low-energy (blue) vertices, max_b={}", max_b);
        assert!(colors.iter().any(|c| c[0] > c[2] + 0.2), "no red-dominant vertices");
        assert!(colors.iter().any(|c| c[2] > c[0] + 0.2), "no blue-dominant vertices");
        // NaN box on the sphere → gray vertices (0.30, 0.30, 0.30)
        let gray = colors.iter().filter(|c| (c[0] - 0.30).abs() < 1e-4).count();
        assert!(gray >= 4, "expected gray NaN vertices, got {}", gray);
        // Opaque preset → alpha 1.0
        assert!(colors.iter().all(|c| c[3] == 1.0));
    }

    /// Mode 8: the shell (first radial min ≈ well at 2.4 Å) is present and
    /// energy-capped; the shell wells are low-energy (blue).
    #[test]
    fn migration_surface_shell() {
        let cube = test_cube();
        let lattice = cube.to_lattice();
        let centers = detect_cage_centers(&cube);
        let mesh = migration_surface_mesh(
            &cube.field, cube.nx, &lattice,
            &centers, 3.0, true,
            0.0, 0.5, IsoMaterial::SemiTransparent,
        ).expect("migration surface must build");
        let nv = mesh.count_vertices();
        // 4 cages × 4704 grid points, minus pole merging and welded dupes
        assert!(nv > 5000, "expected shells, got only {} vertices", nv);
        assert!(nv < 4 * 4704 * 2, "suspicious vertex count {}", nv);
        let colors = colors_of(&mesh);
        // Shell wells ≈ E_min (blue) present
        assert!(colors.iter().any(|c| c[2] > c[0] + 0.2), "no blue shell wells");
        assert!(colors.iter().all(|c| c[3] == 0.7), "SemiTransparent alpha");
    }
}
