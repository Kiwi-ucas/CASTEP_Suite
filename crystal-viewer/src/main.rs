//! Crystal Viewer — Interactive 3D crystal structure visualization

mod crystal; mod resources; mod picking; mod ui; mod pes; mod slab;
mod cube_reader; mod marching_cubes; mod volume_render; mod slice_plane;
mod sphere_section;
mod render_export;

use bevy::prelude::*;
use bevy::input::mouse::{MouseMotion, MouseScrollUnit, MouseWheel};
use bevy::render::mesh::{Mesh, Indices, PrimitiveTopology};
use bevy_egui::EguiContexts;
use crystal::{CrystalData, InPlaneBasis, Lattice, PhononModesData};
use picking::{PickingState, click_pick, hover_pick, highlight_atoms};
use ui::{AtomInfo, CrystalMeta, ui_system};
use pes::PesData;
use cube_reader::{CubeData, is_cube, parse_cube};
use marching_cubes::marching_cubes_mesh;
use volume_render::{VolumeMaterial, VolumeParams, volume_proxy_mesh, build_volume_texture, update_volume};
use slice_plane::{generate_slice_texture, slice_plane_mesh};
use std::f32::consts::PI;
use std::env;

fn main() {
    let args: Vec<String> = env::args().collect();
    let json_path = args.get(1).map(|s| s.as_str()).unwrap_or("");
    // Build marker — lets the user verify they are running THIS binary
    // (mode 8: Export PLY / E key, Bevy-native render export).
    eprintln!("[viewer] build v0.3.5+bevyrender (mode 8: Export PLY / Render with Bevy; mode 9: raw surface + Euler χ)");

    // Headless structure-build mode: apply slab / vacuum / supercell builders
    // to a structure JSON and write the result — no window, no GPU.
    //   crystal-viewer --build INPUT.json [--slab h,k,l,s,T[,u,v,basis,orth]]
    //                          [--slab-uv ui,uj,uk,vi,vj,vk]
    //                          [--vacuum axis,V[,pos]]
    //                          [--supercell x,y,z] [--out OUT.json]
    //                          [--order slab,vacuum,supercell]
    // Steps run in --order order (default: slab, vacuum, supercell);
    // vacuum must come after slab. s/T are in Å (T = layer span: N = round(T/d)+1 layers; T=0 → 1 layer);
    // basis 0=primitive 1=orthogonal 2=conventional; axis 1=a 2=b 3=c;
    // both 0/1; pos 0..=1.
    if args.get(1).is_some_and(|s| s == "--build") {
        std::process::exit(run_build_mode(&args));
    }

    App::new()
        .add_plugins(DefaultPlugins)
        .add_plugins(bevy_egui::EguiPlugin)
        .add_plugins(volume_render::VolumePlugin)
        .insert_resource(CrystalPath(json_path.to_string()))
        .init_resource::<PanelRects>()
        .init_resource::<RenderSettings>()
        .init_resource::<SlabState>()
        .init_resource::<BondEdit>()
        .add_systems(Startup, setup)
        .insert_resource(RotateState { angle_deg: 45.0 })
        .add_systems(Update, (ui_system, orbit_camera).chain())
        .add_systems(Update, rotate_camera_keys.after(ui_system))
        .add_systems(Update, (click_pick, hover_pick).chain().after(ui_system))
        .add_systems(Update, highlight_atoms.after(ui_system))
        .add_systems(Update, move_selected_atom.after(highlight_atoms))
        .add_systems(Update, sync_bond_transforms.after(move_selected_atom))
        .add_systems(Update, add_atom_system)
        .add_systems(Update, delete_atom_system.after(ui_system).before(rebuild_structure_system))
        .add_systems(Update, (display_mode_system, sync_atom_radii).chain())
        .add_systems(Update, apply_atom_visibility.after(display_mode_system))
        .add_systems(Update, sync_axes_visibility.after(display_mode_system))
        .add_systems(Update, (toggle_projection, sync_arrow_visibility))
        .add_systems(Update, (toggle_surface_combined, update_color_clip, update_pes_surface).chain().after(ui_system))
        .add_systems(Update, toggle_pes3d_mode.after(ui_system))
        .add_systems(Update, (update_isosurface, update_isosurface_mesh).chain().after(ui_system))
        .add_systems(Update, update_surface_mesh.after(ui_system))
        .add_systems(Update, render_export::start_offscreen_render.after(ui_system))
        .add_systems(Update, apply_render_params.after(ui_system))
        .add_systems(Update, update_volume.after(ui_system))
        .add_systems(Update, update_slices_inner.after(ui_system))
        .add_systems(Update, auto_exit_system)
        .add_systems(Update, auto_render_system.after(ui_system))
        .add_systems(Update, auto_ui_screenshot_system.after(ui_system))
        .add_systems(
            Update,
            (
                auto_slab_system,
                apply_slab_system,
                apply_vacuum_system,
                apply_supercell_system,
                apply_reset_system,
                apply_bond_edit_system,
                rebuild_structure_system,
            )
                .chain()
                .after(ui_system),
        )
        .add_systems(Update, slab_preview_system.after(rebuild_structure_system))
        .add_systems(Update, supercell_preview_system.after(rebuild_structure_system))
        .add_systems(Update, ply_export_key_system.after(ui_system))
        .run();
}

/// Debug/test hook: `CRYSTAL_VIEWER_AUTOEXIT=<seconds>` sends AppExit after
/// that many seconds — the exact same teardown path as closing the window,
/// for reproducing exit crashes headlessly (no-op when unset).
fn auto_exit_system(
    time: Res<Time>,
    mut timer: Local<Option<Timer>>,
    mut exit: EventWriter<AppExit>,
) {
    let Ok(s) = std::env::var("CRYSTAL_VIEWER_AUTOEXIT") else { return };
    if timer.is_none() {
        let secs: f32 = s.parse().unwrap_or(5.0);
        *timer = Some(Timer::from_seconds(secs, TimerMode::Once));
    }
    if let Some(t) = timer.as_mut() {
        t.tick(time.delta());
        if t.finished() {
            eprintln!("[viewer] auto-exit (CRYSTAL_VIEWER_AUTOEXIT)");
            exit.send(AppExit::Success);
        }
    }
}

#[derive(Resource)] struct CrystalPath(String);
/// Render pipeline state: the UI writes `request` (Render button),
/// the Bevy-native offscreen render system consumes it.
#[derive(Resource)]
pub struct RenderSettings {
    /// Set by the Render button; consumed (reset to false) by the system.
    pub request: bool,
    /// Render button → opens the render settings dialog.
    pub show_dialog: bool,
    /// E-key / button request to export the PLY (consumed by the UI).
    pub request_ply: bool,
    /// Last pipeline result, shown in the dialog.
    pub last_status: std::sync::Arc<std::sync::Mutex<String>>,
    /// True while an offscreen render is in flight (blocks new requests).
    pub rendering: std::sync::Arc<std::sync::atomic::AtomicBool>,
    // ── output settings ──
    pub width: u32,
    pub height: u32,
    pub format: render_export::ImgFormat,
    // ── live scene parameters (bound to the viewer in real time, so the
    //    render dialog edits are literally what you see on screen) ──

    pub key_lux: f32,
    pub fill_lux: f32,
    pub ambient_lux: f32,
    /// Background clear color (sRGB, 0..1 per channel).
    pub bg_r: f32,
    pub bg_g: f32,
    pub bg_b: f32,
    pub shadows_enabled: bool,
    /// Anti-aliasing sample count on the camera: 1 (off), 2, 4 or 8.
    pub msaa_samples: u32,
    pub atom_roughness: f32,
    pub atom_metallic: f32,
    pub tonemap: render_export::TonemapChoice,
}
impl Default for RenderSettings {
    fn default() -> Self {
        Self {
            request: false, show_dialog: false, request_ply: false,
            last_status: std::sync::Arc::new(std::sync::Mutex::new(String::new())),
            rendering: std::sync::Arc::new(std::sync::atomic::AtomicBool::new(false)),
            width: 1920, height: 1080,
            format: render_export::ImgFormat::Png,
            key_lux: 4000.0, fill_lux: 2000.0, ambient_lux: 80.0,
            bg_r: 43.0 / 255.0, bg_g: 44.0 / 255.0, bg_b: 47.0 / 255.0,
            shadows_enabled: false,
            msaa_samples: 4,
            atom_roughness: 0.5, atom_metallic: 0.2,
            tonemap: render_export::TonemapChoice::TonyMcMapface,
        }
    }
}
impl RenderSettings {
    /// Restore every editable render parameter to its default value while
    /// keeping the runtime flags (request/show_dialog/status/rendering).
    pub fn reset_params(&mut self) {
        let d = Self::default();
        self.width = d.width; self.height = d.height; self.format = d.format;
        self.key_lux = d.key_lux; self.fill_lux = d.fill_lux;
        self.ambient_lux = d.ambient_lux;
        self.bg_r = d.bg_r; self.bg_g = d.bg_g; self.bg_b = d.bg_b;
        self.shadows_enabled = d.shadows_enabled;
        self.msaa_samples = d.msaa_samples;
        self.atom_roughness = d.atom_roughness; self.atom_metallic = d.atom_metallic;
        self.tonemap = d.tonemap;
    }
}
#[derive(Resource, Clone)] struct CrystalStore { data: CrystalData, json_path: String }

/// Save a modified structure. NEVER overwrites a non-JSON input file (a
/// user's .cube/.cif/.pdb) — the Fortran handoff JSON is always named
/// `*.json`, so only that is written in place; anything else goes to a
/// `<stem>_modified.json` sidecar. (Writing the crystal JSON back over a PES
/// cube used to silently destroy the user's data.)
fn save_modified_structure(crystal: &CrystalStore) {
    let path = &crystal.json_path;
    let target = if path.to_ascii_lowercase().ends_with(".json") {
        path.clone()
    } else {
        let mut p = std::path::PathBuf::from(path);
        let stem = p.file_stem().map(|s| s.to_string_lossy().into_owned())
            .unwrap_or_else(|| "structure".to_string());
        p.set_file_name(format!("{}_modified.json", stem));
        p.to_string_lossy().into_owned()
    };
    if let Err(e) = crystal.data.write_to_file(&target) {
        eprintln!("  Failed to save modified positions: {}", e);
    }
}
#[derive(Resource)] struct LatticeData { vecs: [Vec3; 3], inv: [Vec3; 3] }
#[derive(Resource)] pub(crate) struct ImageOffsets(pub(crate) Vec<Vec3>);  // fractional offset for each expanded atom

/// egui panel screen rects — used to block camera zoom/pick when mouse is over UI
#[derive(Resource, Default)]
pub struct PanelRects {
    pub left:   Option<bevy_egui::egui::Rect>,
    pub right:  Option<bevy_egui::egui::Rect>,
    pub bottom: Option<bevy_egui::egui::Rect>,
}

/// State machine for Add Atom UI flow
#[derive(Resource, Default)]
struct AddAtomState {
    show_table: bool,
    selected_element: Option<String>,
    coord_x: String,
    coord_y: String,
    coord_z: String,
    /// (element, frac_x, frac_y, frac_z) — populated by UI, consumed by add_atom_system
    pending: Option<(String, f32, f32, f32)>,
    next_id: u32,
}

#[derive(Resource)]
struct CachedSphere(Handle<Mesh>);
#[derive(Resource)] struct MoveState { step: f32 }
#[derive(Resource)] pub struct RotateState { pub angle_deg: f32 }
#[derive(Component)] pub struct MainCamera;
#[derive(Component)] struct FollowCamera;
/// Light-rig markers for the render parameter panel.
#[derive(Component)] struct KeyLight;
#[derive(Component)] struct FillLight;
#[derive(Component)] struct AtomMarker;
/// Bond cylinder. `a`/`b` index the displayed atom images in
/// `PickingState.atom_positions`; `base_len` is the cylinder mesh's built
/// length, so `sync_bond_transforms` can stretch it when an atom moves.
#[derive(Component)] struct BondMarker { a: usize, b: usize, base_len: f32 }
#[derive(Component)] struct CellMarker;
#[derive(Component)] struct DisplacementArrow;
#[derive(Component)] struct SlabPreviewMarker;
#[derive(Component)] struct SupercellPreviewMarker;

/// Slab cross-section + vacuum layer state (Cell Parameters panel).
/// String fields hold the user's typed input (Miller indices, slab
/// position); parsed on apply/preview. `req_*` are one-shot flags
/// consumed by the apply systems; `snapshot` enables Reset.
#[derive(Resource)]
pub struct SlabState {
    // ── Cross-section (hkl) inputs ──
    pub h_str: String,
    pub k_str: String,
    pub l_str: String,
    /// Slab start position s along the normal, in Å ("" → 0).
    pub start_str: String,
    /// s as a fraction of the layer period (gidx·d_hkl); synced with
    /// `start_str` (the last-edited field wins; see the dirty flags).
    pub s_frac_str: String,
    /// Slab layer span in Å: distance between the first and last of the
    /// N kept layers, where N = round(T/d_true)+1 (T = 0 → single layer).
    pub thickness: f32,
    /// T as a fraction of the layer period; synced with `thickness`.
    pub t_frac_str: String,
    /// In-plane supercell expansion (U horizontal × V vertical).
    pub u: u8,
    pub v: u8,
    /// In-plane 2D basis choice.
    pub basis: InPlaneBasis,
    /// Orthogonal candidate index (0 = smallest area).
    pub orth_idx: u8,
    /// MS-style explicit in-plane vectors `(i j k)` as typed strings
    /// ("0 1 0" / "0,1,0" / "(0 1 0)"). Non-empty → override `u`/`v`
    /// and `basis` (Materials Studio supercell-matrix rows).
    pub u_vec_str: String,
    pub v_vec_str: String,
    /// U/V definition mode for the slab popup:
    /// 0 = integer (in-plane basis × U/V DragValues — vec fields ignored),
    /// 1 = explicit (i j k) vectors (vec text fields active; empty
    ///     fields fall back to basis × U/V inside build_slab).
    /// Only the active mode's fields are shown in the UI.
    pub uv_mode: u8,
    // ── Vacuum layer inputs ──
    /// Vacuum thickness V in Å.
    pub vac_thickness: f32,
    /// Total cell thickness along the vacuum axis: c = T_eff + V
    /// (coupled with `vac_thickness`; 0 = follow V / "Auto").
    pub vac_cell: f32,
    /// Text mirror of `vac_cell` for the vacuum popup's c input:
    /// empty = auto mode (the field displays "Auto"); otherwise the
    /// value the user typed, which becomes `vac_cell`.
    pub vac_c_str: String,
    /// 1, 2, 3 → a, b, c.
    pub vac_axis: u8,
    /// Legacy placement flag (superseded by `vac_pos` when > 0).
    pub vac_both: bool,
    /// Vertical position of the structure in the final cell, 0..=1:
    /// 0 = bottom (vacuum on top), 0.5 = centred, 1 = top (vacuum below).
    pub vac_pos: f32,
    /// Last parsed (h,k,l) — used to re-derive the fractional s/T
    /// displays when the Miller indices change.
    pub last_hkl: (i32, i32, i32),
    // ── Supercell inputs ──
    /// Integer multipliers along a, b, c (1,1,1 = the current cell).
    pub sc_x: i32,
    pub sc_y: i32,
    pub sc_z: i32,
    // ── One-shot requests / flags ──
    pub req_slab: bool,
    pub req_vacuum: bool,
    pub req_supercell: bool,
    pub req_reset: bool,
    /// Set by the apply systems; consumed by rebuild_structure_system.
    pub rebuild: bool,
    pub preview_slab: bool,
    pub preview_vacuum: bool,
    pub preview_supercell: bool,
    // ── Dual-input sync: which field was edited this frame ──
    pub s_frac_dirty: bool,
    pub start_dirty: bool,
    pub t_frac_dirty: bool,
    pub thick_dirty: bool,
    pub vac_v_dirty: bool,
    pub vac_c_dirty: bool,
    /// Popup windows: slab / vacuum / supercell settings (the right
    /// panel only shows the three buttons that open these).
    pub slab_open: bool,
    pub vacuum_open: bool,
    pub supercell_open: bool,
    // ── Panel feedback ──
    pub error: String,
    pub snapshot: Option<CrystalData>,
}

impl Default for SlabState {
    fn default() -> Self {
        SlabState {
            h_str: "0".into(),
            k_str: "0".into(),
            l_str: "1".into(),
            start_str: String::new(),
            s_frac_str: String::new(),
            thickness: 0.0, // 0 → single layer
            t_frac_str: String::new(),
            u: 1,
            v: 1,
            basis: InPlaneBasis::Primitive,
            orth_idx: 0,
            u_vec_str: String::new(),
            v_vec_str: String::new(),
            uv_mode: 0,
            vac_thickness: 15.0,
            vac_cell: 0.0, // 0 = follow
            vac_c_str: String::new(), // empty = "Auto"
            vac_axis: 3,
            vac_both: false,
            vac_pos: 0.0,
            last_hkl: (0, 0, 0),
            req_slab: false,
            req_vacuum: false,
            req_supercell: false,
            req_reset: false,
            rebuild: false,
            preview_slab: false,
            preview_vacuum: false,
            preview_supercell: false,
            sc_x: 1,
            sc_y: 1,
            sc_z: 1,
            s_frac_dirty: false,
            start_dirty: false,
            t_frac_dirty: false,
            thick_dirty: false,
            vac_v_dirty: false,
            vac_c_dirty: false,
            slab_open: false,
            vacuum_open: false,
            supercell_open: false,
            error: String::new(),
            snapshot: None,
        }
    }
}

/// Phonon eigenvector + Born charge visualization state.

#[derive(Resource, Clone)]
pub struct PhononState {
    pub frequency: f32,
    pub ir_intensity: f32,
    pub mode_charge_norm: f32,
    pub mode_index: u32,
    pub scale_factor: f32,
    pub show_arrows: bool,
}

#[derive(Resource)]
#[derive(Component)]
struct CellAxes;

#[derive(Resource, Clone)]
pub struct PesState {
    pub plane: String,
    pub nx: usize,
    pub ny: usize,
    pub e_min: f64,
    pub e_max: f64,
    pub scan_mode: String,
    pub has_energies: bool,
    pub show_surface: bool,
    pub color_step: i32,
}

/// Convert step counter to color_clip f32 (exponential, symmetric).
const COLOR_STEP_MIN: i32 = 0;
const COLOR_STEP_MAX: i32 = 13;
fn step_to_clip(step: i32) -> f32 {
    (0.8_f32.powi(step)).max(0.05)
}

#[derive(Component)]
struct PesSurface;

#[derive(Clone, PartialEq)]
pub enum VisMode { Isosurface, Volume, Slice, Sphere, Migration, MigrationRaw }

#[derive(Clone, Copy, PartialEq, Eq, Default)]
pub enum IsoMaterial {
    #[default]
    Opaque,           // alpha = 1.0, no transparency
    SemiTransparent,  // alpha = 0.7, light transparency
    Transparent,      // alpha = 0.3, heavy transparency
}

impl IsoMaterial {
    pub fn alpha(&self) -> f32 {
        match self {
            IsoMaterial::Opaque => 1.0,
            IsoMaterial::SemiTransparent => 0.7,
            IsoMaterial::Transparent => 0.3,
        }
    }

    pub fn name(&self) -> &'static str {
        match self {
            IsoMaterial::Opaque => "Opaque",
            IsoMaterial::SemiTransparent => "Semi-transparent",
            IsoMaterial::Transparent => "Transparent",
        }
    }
}

#[derive(Resource, Clone)]
#[allow(dead_code)]
pub struct Pes3dState {
    pub nx: usize, pub ny: usize, pub nz: usize,
    pub e_min: f32, pub e_max: f32,
    pub color_min: f32, pub color_max: f32,  // user-configurable color mapping range
    pub clip_x: [f32; 2], pub clip_y: [f32; 2], pub clip_z: [f32; 2],  // fractional clipping ranges [0,1]
    pub has_energies: bool, pub has_expanded: bool,
    pub show_surface: bool, pub vis_mode: VisMode,
    pub color_clip: f32, pub iso_value: f32,
    pub iso_step: f32,  // user-configurable isosurface step size (eV)
    pub iso_material: IsoMaterial,  // material preset
    pub sphere_center_idx: usize,     // mode 7: cube atom index (usize::MAX = custom frac)
    pub sphere_center_custom: [f32; 3],  // mode 7: custom center (fractional)
    pub sphere_radius: f32,           // mode 7: sphere radius (Å)
    pub mig_e_cap: f32,               // mode 8: max relative energy on the surface (eV)
    pub mig_show_shell: bool,         // mode 8: show cage shells
    pub alpha_scale: f32,   // volume render: opacity multiplier
    pub alpha_falloff: f32, // volume render: gaussian window width (energy layer selector)
    pub vol_iso_ref: f32,   // volume render: band-pass window center (eV)
    pub vol_steps: u32,     // volume render: ray-march step count
    pub slice_axis: u8, pub slice_pos: f32,
    /// Mode 9: topology (Euler characteristic + counts) of the last built RAW
    /// migration surface. `None` until a raw surface has been built in this
    /// session. Carried here (not in a separate resource) because `ui_system`
    /// is already at Bevy 0.15's 16-system-parameter limit.
    pub raw_topo: Option<crate::sphere_section::MeshTopology>,
}
#[derive(Resource)] pub struct CubeResource(pub CubeData);
#[derive(Component)] struct IsoSurface;
#[derive(Component)] pub struct VolumeProxy;
#[derive(Component)] struct SlicePlaneMesh;
#[derive(Component)] pub(crate) struct SphereSurface;  // mode 7 sphere + mode 8 migration mesh

#[derive(Resource)]
pub struct DisplayMode {
    mode: u8,          // 1=ball-stick, 2=space-filling, 3=wireframe
    show_bonds: bool,
    show_cell: bool,
    show_axes: bool,
    show_atoms: bool,  // hide/show all atoms (observe the PES surface alone)
}

/// One end of a hand-made bond: the parent atom plus the fractional image
/// offset of the displayed periodic image the user actually clicked (the
/// third value returned by `CrystalData::display_positions()`). Keeping the
/// image identity is essential: in a periodic cell the same parent atom is
/// drawn at many symmetry-equivalent images, and a bond must connect the two
/// images that were clicked, not some other closest pair.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BondEnd {
    pub parent: usize,
    pub offset: [f32; 3],
}

impl BondEnd {
    /// Does this endpoint refer to the displayed image `(parent, offset)`?
    pub fn matches_image(&self, parent: usize, offset: Vec3) -> bool {
        self.parent == parent
            && (self.offset[0] - offset.x).abs() < 1e-4
            && (self.offset[1] - offset.y).abs() < 1e-4
            && (self.offset[2] - offset.z).abs() < 1e-4
    }
}

/// Interactive bond editing: click two atoms in the 3D view to add a hand-made
/// bond (Add mode) or remove one (Remove mode). The pair lists themselves live
/// in `CrystalData` (`manual_bonds` / `manual_bond_offsets` / `removed_bonds`)
/// so they persist in the auto-saved JSON. Only hand-made bonds are drawn at
/// present; the automatic bond generator is disabled (the B key is reserved
/// for a future neural-potential bond predictor).
#[derive(Resource)]
pub struct BondEdit {
    /// 0 = off, 1 = add bond, 2 = remove bond.
    pub mode: u8,
    /// First clicked endpoint (parent + displayed-image offset; highlighted).
    pub first: Option<BondEnd>,
    /// A completed click pair waiting to be applied next frame.
    pub pending: Option<(BondEnd, BondEnd)>,
    /// UI request: drop every hand-made bond override.
    pub clear_requested: bool,
    /// Short status line shown in the panel.
    pub status: String,
}

impl Default for BondEdit {
    fn default() -> Self {
        Self {
            mode: 0,
            first: None,
            pending: None,
            clear_requested: false,
            status: String::new(),
        }
    }
}

impl BondEdit {
    pub fn is_active(&self) -> bool { self.mode != 0 }
}

/// Saved initial camera state for R-key reset
#[derive(Resource)]
struct CameraInit(CameraState);

#[derive(Resource, Clone)]
pub struct CameraState { pub focus: Vec3, pub radius: f32, pub rot: Quat }

#[derive(Default)] struct InputState { rotating: bool }

#[derive(Resource, PartialEq)]
pub enum ProjMode { Perspective, Orthographic }

fn ortho_projection(scale: f32) -> Projection {
    Projection::Orthographic(OrthographicProjection {
        scaling_mode: bevy::render::camera::ScalingMode::AutoMin {
            min_width: scale, min_height: scale,
        },
        near: -1000.0, far: 1000.0,
        ..OrthographicProjection::default_3d()
    })
}

fn toggle_projection(
    keys: Res<ButtonInput<KeyCode>>,
    mut proj_mode: ResMut<ProjMode>,
    mut ortho_scale: ResMut<OrthoScale>,
    mut cam_state: ResMut<CameraState>,
    mut camera_q: Query<&mut Projection, With<MainCamera>>,
    mut contexts: EguiContexts,
) {
    if contexts.try_ctx_mut().is_some_and(|c| c.wants_keyboard_input()) { return; }
    if keys.just_pressed(KeyCode::KeyP) {
        *proj_mode = match *proj_mode {
            ProjMode::Perspective => {
                // Sync: derive ortho_scale from perspective radius
                ortho_scale.0 = cam_state.radius * 1.09;
                ProjMode::Orthographic
            }
            ProjMode::Orthographic => {
                // Sync: derive perspective radius from ortho_scale
                cam_state.radius = ortho_scale.0 / 1.09;
                ProjMode::Perspective
            }
        };
        let Ok(mut proj) = camera_q.get_single_mut() else { return };
        *proj = match *proj_mode {
            ProjMode::Perspective => Projection::Perspective(PerspectiveProjection {
                fov: 1.0, ..default()
            }),
            ProjMode::Orthographic => ortho_projection(ortho_scale.0),
        };
    }
}

#[derive(Resource)]
pub struct OrthoScale(pub f32);  // vertical world units visible in ortho mode

fn orbit_camera(
    mut camera_q: Query<&mut Transform, (With<MainCamera>, Without<FollowCamera>)>,
    mut proj_q: Query<&mut Projection, With<MainCamera>>,
    mut light_q: Query<&mut Transform, With<FollowCamera>>,
    mut cam_state: ResMut<CameraState>,
    cam_init: Res<CameraInit>,
    proj_mode: Res<ProjMode>,
    mut ortho_scale: ResMut<OrthoScale>,
    mut contexts: EguiContexts,
    mut input: Local<InputState>,
    mouse_btn: Res<ButtonInput<MouseButton>>,
    mut mouse_motion: EventReader<MouseMotion>,
    mut mouse_wheel: EventReader<MouseWheel>,
    keys: Res<ButtonInput<KeyCode>>,
    panel_rects: Res<PanelRects>,
) {
    let Ok(mut cam) = camera_q.get_single_mut() else { return };

    // Don't start rotations / zooms while interacting with egui (panels AND
    // floating dialogs — the render menu etc.).
    let ui_capture = contexts.try_ctx_mut().is_some_and(|c| c.wants_pointer_input());

    // Right mouse → rotate using local axes (no gimbal lock)
    if !ui_capture && mouse_btn.just_pressed(MouseButton::Right) { input.rotating = true; }
    if mouse_btn.just_released(MouseButton::Right) { input.rotating = false; }

    for motion in mouse_motion.read() {
        let d = motion.delta;
        if input.rotating {
            let right = cam_state.rot * Vec3::X;
            let up    = cam_state.rot * Vec3::Y;
            let delta = Quat::from_axis_angle(right, -d.y * 0.005)
                      * Quat::from_axis_angle(up,    -d.x * 0.005);
            cam_state.rot = (delta * cam_state.rot).normalize();
        }
    }

    let Some(ctx) = contexts.try_ctx_mut() else { return; };
    let over_panel = ctx.input(|i| i.pointer.interact_pos()).map_or(false, |pos| {
        panel_rects.left.map_or(false, |r| r.contains(pos))
            || panel_rects.right.map_or(false, |r| r.contains(pos))
            || panel_rects.bottom.map_or(false, |r| r.contains(pos))
    });
    for ev in mouse_wheel.read() {
        if over_panel || ui_capture { continue; }
        let dy = match ev.unit {
            MouseScrollUnit::Line => ev.y * 0.1,
            MouseScrollUnit::Pixel => ev.y * 0.001,
        };
        if *proj_mode == ProjMode::Orthographic {
            ortho_scale.0 = (ortho_scale.0 - dy * ortho_scale.0 * 0.1).clamp(1.0, 200.0);
            cam_state.radius = ortho_scale.0 / 1.09;  // keep in sync
            // Rebuild ortho projection with new scale
            if let Ok(mut proj) = proj_q.get_single_mut() {
                *proj = ortho_projection(ortho_scale.0);
            }
        } else {
            cam_state.radius = (cam_state.radius - dy * cam_state.radius * 0.1).clamp(1.0, 100.0);
            ortho_scale.0 = cam_state.radius * 1.09;  // keep in sync
        }
    }

    if keys.just_pressed(KeyCode::KeyR) {
        *cam_state = cam_init.0.clone();
        ortho_scale.0 = cam_init.0.radius * 1.09;
        if let Ok(mut proj) = proj_q.get_single_mut() {
            if *proj_mode == ProjMode::Orthographic {
                *proj = ortho_projection(ortho_scale.0);
            }
        }
    }

    // Camera position: from focus, step back radius units along forward (-Z) direction
    let forward = cam_state.rot * Vec3::NEG_Z;
    let pos = cam_state.focus - forward * cam_state.radius;
    cam.translation = pos;
    cam.rotation = cam_state.rot;

    for mut lt in light_q.iter_mut() {
        let cam_right = cam.rotation * Vec3::X;
        let cam_up = cam.rotation * Vec3::Y;
        let lp = pos + cam_right * cam_state.radius * 0.8 + cam_up * cam_state.radius * 0.6;
        lt.translation = lp;
        *lt = lt.looking_at(cam_state.focus, Vec3::Y);
    }
}

// ── Arrow key camera rotation ──

fn rotate_camera_keys(
    keys: Res<ButtonInput<KeyCode>>,
    mut cam_state: ResMut<CameraState>,
    rotate_state: Res<RotateState>,
    mut contexts: EguiContexts,
) {
    if contexts.try_ctx_mut().is_some_and(|c| c.wants_keyboard_input()) { return; }

    let angle_rad = rotate_state.angle_deg.clamp(1.0, 90.0).to_radians();
    let mut delta = Quat::IDENTITY;

    // ← → : yaw around camera's up axis (not world Y)
    let up = cam_state.rot * Vec3::Y;
    if keys.just_pressed(KeyCode::ArrowRight) {
        delta = Quat::from_axis_angle(up, -angle_rad);
    }
    if keys.just_pressed(KeyCode::ArrowLeft) {
        delta = Quat::from_axis_angle(up, angle_rad);
    }

    // ↑ ↓ : pitch around camera's right axis
    if keys.just_pressed(KeyCode::ArrowUp) {
        let right = cam_state.rot * Vec3::X;
        delta = Quat::from_axis_angle(right, angle_rad);
    }
    if keys.just_pressed(KeyCode::ArrowDown) {
        let right = cam_state.rot * Vec3::X;
        delta = Quat::from_axis_angle(right, -angle_rad);
    }

    if delta != Quat::IDENTITY {
        cam_state.rot = (delta * cam_state.rot).normalize();
    }
}

// ── Atom movement ──

fn move_selected_atom(
    keys: Res<ButtonInput<KeyCode>>,
    mut picking: ResMut<PickingState>,
    mut atoms: Query<&mut Transform, With<AtomMarker>>,
    mut contexts: EguiContexts,
    move_state: Res<MoveState>,
    mut crystal: ResMut<CrystalStore>,
    lattice: Res<LatticeData>,
    offsets: Res<ImageOffsets>,
) {
    if contexts.try_ctx_mut().is_some_and(|c| c.wants_keyboard_input()) { return; }
    if picking.selected < 0 { return; }
    let i = picking.selected as usize;
    if i >= picking.parent_indices.len() { return; }

    let step = move_state.step.clamp(0.01, 10.0);
    let mut dx = 0.0_f32;
    let mut dy = 0.0_f32;
    let mut dz = 0.0_f32;

    if keys.just_pressed(KeyCode::KeyH) { dx = step; }
    if keys.just_pressed(KeyCode::KeyK) { dx = -step; }
    if keys.just_pressed(KeyCode::KeyU) { dy = step; }
    if keys.just_pressed(KeyCode::KeyM) { dy = -step; }
    if keys.just_pressed(KeyCode::KeyI) { dz = step; }
    if keys.just_pressed(KeyCode::KeyN) { dz = -step; }

    if dx != 0.0 || dy != 0.0 || dz != 0.0 {
        let parent = picking.parent_indices[i];
        let cart_delta = Vec3::new(dx, dy, dz);
        let frac_delta = Lattice::apply_inverse(&lattice.inv, cart_delta);

        if parent < crystal.data.atoms.len() {
            // Get current parent coords in fractional space
            let (mut pf_x, mut pf_y, mut pf_z) = if crystal.data.positions_fractional {
                (crystal.data.atoms[parent].x, crystal.data.atoms[parent].y, crystal.data.atoms[parent].z)
            } else {
                let cart = Vec3::new(crystal.data.atoms[parent].x, crystal.data.atoms[parent].y, crystal.data.atoms[parent].z);
                let frac = Lattice::apply_inverse(&lattice.inv, cart);
                (frac.x, frac.y, frac.z)
            };
            // Apply fractional delta
            pf_x += frac_delta.x;
            pf_y += frac_delta.y;
            pf_z += frac_delta.z;
            // Write back in original storage format
            if crystal.data.positions_fractional {
                crystal.data.atoms[parent].x = pf_x;
                crystal.data.atoms[parent].y = pf_y;
                crystal.data.atoms[parent].z = pf_z;
            } else {
                crystal.data.atoms[parent].x = lattice.vecs[0].x * pf_x + lattice.vecs[1].x * pf_y + lattice.vecs[2].x * pf_z;
                crystal.data.atoms[parent].y = lattice.vecs[0].y * pf_x + lattice.vecs[1].y * pf_y + lattice.vecs[2].y * pf_z;
                crystal.data.atoms[parent].z = lattice.vecs[0].z * pf_x + lattice.vecs[1].z * pf_y + lattice.vecs[2].z * pf_z;
            }
            crystal.data.modified = true;

            // Regenerate all images in fractional space, convert to Cartesian
            let parent_frac = Vec3::new(pf_x, pf_y, pf_z);
            let vecs = &lattice.vecs;
            let siblings: Vec<usize> = picking.parent_indices.iter().enumerate()
                .filter(|(_, &p)| p == parent)
                .map(|(j, _)| j)
                .collect();
            for &j in &siblings {
                let img_frac = parent_frac + offsets.0[j];
                let cart = img_frac.x * vecs[0] + img_frac.y * vecs[1] + img_frac.z * vecs[2];
                picking.atom_positions[j] = cart;
                let entity = picking.atom_entities[j];
                if let Ok(mut transform) = atoms.get_mut(entity) {
                    transform.translation = cart;
                }
            }
        }

        picking.modified = true;

        // Auto-save modified positions (never overwrites the input file)
        save_modified_structure(&crystal);
    }
}

fn add_atom_system(
    mut add_state: ResMut<AddAtomState>,
    mut crystal: ResMut<CrystalStore>,
    mut picking: ResMut<PickingState>,
    mut offsets: ResMut<ImageOffsets>,
    mut atom_info: ResMut<ui::AtomInfo>,
    mut materials: ResMut<Assets<StandardMaterial>>,
    sphere: Res<CachedSphere>,
    mut commands: Commands,
    render_settings: Res<RenderSettings>,
) {
    let Some((el, fx, fy, fz)) = add_state.pending.take() else { return };

    let label = format!("new_{}", add_state.next_id);
    add_state.next_id += 1;
    atom_info.labels.push(label.clone());

    // Append to CrystalData
    crystal.data.atoms.push(crystal::AtomData {
        element: el.clone(), x: fx, y: fy, z: fz, label,
    });
    crystal.data.modified = true;

    let parent = crystal.data.atoms.len() - 1;
    let frac = Vec3::new(fx, fy, fz);
    let (positions, image_offsets) = crystal.data.expand_single_atom(frac);

    // Spawn entities for each image
    let color = resources::element_color(&el);
    let mat_handle = materials.add(StandardMaterial {
        base_color: color,
        metallic: render_settings.atom_metallic,
        perceptual_roughness: render_settings.atom_roughness,
        ..default()
    });
    let mut handles = Vec::new();
    let mut entities = Vec::new();
    for pos in &positions {
        let entity = commands.spawn((
            Mesh3d(sphere.0.clone()),
            MeshMaterial3d(mat_handle.clone()),
            Transform::from_translation(*pos),
            AtomMarker,
        )).id();
        handles.push(mat_handle.clone());
        entities.push(entity);
    }

    // Update PickingState
    picking.add_images(positions, handles, entities, parent);

    // Update ImageOffsets
    for off in image_offsets {
        offsets.0.push(off);
    }

    // Update AtomInfo
    atom_info.elements.push(el.clone());
    atom_info.radii.push(resources::covalent_radius(&el));

    // Auto-save
    save_modified_structure(&crystal);
}

/// Keep bond cylinders attached to their atoms: `move_selected_atom` updates
/// `picking.atom_positions` (and the sphere transforms) but never rebuilds the
/// bond meshes, so this system re-derives each bond's mid point, direction and
/// length from the current image positions every frame. Bounds-guarded because
/// a delete can remove images one frame before its queued rebuild replaces the
/// bond entities.
fn sync_bond_transforms(
    picking: Res<PickingState>,
    mut bonds: Query<(&BondMarker, &mut Transform)>,
) {
    for (marker, mut tf) in bonds.iter_mut() {
        if marker.a >= picking.atom_positions.len() || marker.b >= picking.atom_positions.len() {
            continue;
        }
        let a = picking.atom_positions[marker.a];
        let b = picking.atom_positions[marker.b];
        let mid = (a + b) * 0.5;
        let dir = (b - a).normalize_or_zero();
        let len = a.distance(b);
        tf.translation = mid;
        tf.rotation = Quat::from_rotation_arc(Vec3::Y, dir);
        if marker.base_len > 1e-6 {
            tf.scale = Vec3::new(1.0, len / marker.base_len, 1.0);
        }
    }
}

fn sync_atom_radii(
    atom_info: Res<ui::AtomInfo>,
    picking: Res<PickingState>,
    mut atoms: Query<&mut Transform, (With<AtomMarker>, Without<BondMarker>)>,
    display: Res<DisplayMode>,
    mut initialized: Local<bool>,
) {
    // Skip first-frame change detection (resource insertion triggers is_changed)
    if !*initialized { *initialized = true; return; }
    if display.mode != 1 || !atom_info.is_changed() { return; }
    for (i, mut t) in atoms.iter_mut().enumerate() {
        if i < picking.parent_indices.len() {
            let p = picking.parent_indices[i];
            if p < atom_info.elements.len() && p < atom_info.radii.len() {
                let default_r = resources::covalent_radius(&atom_info.elements[p]);
                t.scale = Vec3::splat(atom_info.radii[p] / default_r);
            }
        }
    }
}

fn delete_atom_system(
    keys: Res<ButtonInput<KeyCode>>,
    mut picking: ResMut<PickingState>,
    mut crystal: ResMut<CrystalStore>,
    mut bond_edit: ResMut<BondEdit>,
    mut slab_state: ResMut<SlabState>,
    mut contexts: EguiContexts,
) {
    if contexts.try_ctx_mut().is_some_and(|c| c.wants_keyboard_input()) { return; }
    if !keys.just_pressed(KeyCode::KeyD) || picking.selected < 0 { return; }
    let i = picking.selected as usize;
    if i >= picking.parent_indices.len() { return; }
    let parent = picking.parent_indices[i];
    if parent >= crystal.data.atoms.len() { return; }

    // Remove from canonical data. The atom list changes, so the bond overrides
    // (indexed by parent atom) must be re-indexed as well.
    crystal.data.atoms.remove(parent);
    crystal.data.remap_bond_overrides_after_delete(parent);
    // The full rebuild below refreshes atoms, bonds, picking state, offsets and
    // AtomInfo from the new list — an atom-index-based edit in place would
    // leave stale bond meshes and picking indices behind.
    bond_edit.first = None;
    bond_edit.pending = None;
    slab_state.rebuild = true;

    picking.selected = -1;
    crystal.data.modified = true;
    save_modified_structure(&crystal);
}

// ── Geometry ──

fn uv_sphere(radius: f32, sec: u32, stk: u32) -> Mesh {
    let mut pos = Vec::new(); let mut nrm = Vec::new(); let mut idx = Vec::new();
    for i in 0..=stk {
        let phi = PI * i as f32 / stk as f32;
        let y = -radius * phi.cos(); let rr = radius * phi.sin();
        for j in 0..=sec {
            let t = 2.0 * PI * j as f32 / sec as f32;
            let x = rr * t.cos(); let z = rr * t.sin();
            pos.push([x, y, z]);
            let len = (x*x + y*y + z*z).sqrt().max(0.0001);
            nrm.push([x/len, y/len, z/len]);
        }
    }
    for i in 0..stk { for j in 0..sec {
        let f = i * (sec + 1) + j; let s = f + sec + 1;
        idx.extend_from_slice(&[f, s, f+1, s, s+1, f+1]);
    }}
    let mut m = Mesh::new(PrimitiveTopology::TriangleList, Default::default());
    m.insert_attribute(Mesh::ATTRIBUTE_POSITION, pos);
    m.insert_attribute(Mesh::ATTRIBUTE_NORMAL, nrm);
    m.insert_indices(Indices::U32(idx));
    m
}

// ── Scene ──

/// Percentile of the valid (finite) field values — used for the default
/// color-mapping range so that outlier points don't wash out the colormap.
fn energy_percentile(field: &[f32], p: f64) -> f32 {
    let mut vals: Vec<f32> = field.iter().filter(|v| v.is_finite()).copied().collect();
    if vals.is_empty() { return 0.0; }
    vals.sort_by(|a, b| a.total_cmp(b));
    let i = p * (vals.len() - 1) as f64;
    let lo = i.floor() as usize;
    let hi = i.ceil() as usize;
    let frac = (i - lo as f64) as f32;
    vals[lo] + (vals[hi] - vals[lo]) * frac
}

// ────────────────────────────────────────────────────────────
//  Slab cross-section / vacuum layer systems
// ────────────────────────────────────────────────────────────

const MAX_SLAB_ATOMS: usize = 50000;

/// Parse a `(i j k)` in-plane vector field: "0 1 0", "0,1,0" or
/// "(0 1 0)" → Some([0,1,0]); empty → Some(None) (feature off);
/// malformed → None.
fn parse_iv_vec(s: &str) -> Option<Option<[i32; 3]>> {
    let t = s.trim().replace(',', " ").replace("(", " ").replace(")", " ");
    let t = t.trim();
    if t.is_empty() {
        return Some(None);
    }
    let parts: Vec<i32> = t
        .split_whitespace()
        .map(|p| p.trim().parse::<i32>().ok())
        .collect::<Option<Vec<i32>>>()?;
    if parts.len() != 3 {
        return None;
    }
    Some(Some([parts[0], parts[1], parts[2]]))
}

/// Parse the slab panel's string fields. Returns
/// (h, k, l, s_ang, u_vec, v_vec).
fn parsed_slab_inputs(s: &SlabState) -> Option<(i32, i32, i32, f32, Option<[i32; 3]>, Option<[i32; 3]>)> {
    let h = s.h_str.trim().parse::<i32>().ok()?;
    let k = s.k_str.trim().parse::<i32>().ok()?;
    let l = s.l_str.trim().parse::<i32>().ok()?;
    let st = s.start_str.trim();
    let start = if st.is_empty() { 0.0 } else { st.parse::<f32>().ok()? };
    let u_vec = parse_iv_vec(&s.u_vec_str)?;
    let v_vec = parse_iv_vec(&s.v_vec_str)?;
    Some((h, k, l, start, u_vec, v_vec))
}

/// Full `SlabParams` from the panel state (preview + apply share it).
fn slab_params_from_state(s: &SlabState) -> Option<slab::SlabParams> {
    let (h, k, l, start, u_vec, v_vec) = parsed_slab_inputs(s)?;
    // U/V definition mode: integer mode ignores the explicit vec fields
    // (even stale text left over from a vector-mode session); vector
    // mode passes the parsed vectors through (empty fields fall back to
    // basis × U/V inside build_slab).
    let (u_vec, v_vec) = if s.uv_mode == 1 {
        (u_vec, v_vec)
    } else {
        (None, None)
    };
    Some(slab::SlabParams {
        h, k, l,
        start_ang: start,
        thickness_ang: s.thickness,
        u: s.u,
        v: s.v,
        basis: s.basis,
        orth_idx: s.orth_idx,
        u_vec,
        v_vec,
    })
}

/// Apply the requested slab cross-section (set by the panel or the
/// CRYSTAL_VIEWER_AUTO_SLAB hook). Replaces the canonical structure and
/// triggers a full entity rebuild.
/// Refit the camera to the structure's bounding box. Called after
/// slab/vacuum/reset so the new (usually much taller or narrower) cell
/// is re-centred and re-scaled instead of staying framed on the old
/// cell — the main cause of the "atoms look displaced" confusion.
fn refit_camera_to_cell(
    data: &CrystalData,
    cam_state: &mut CameraState,
    cam_init: &mut CameraInit,
    ortho_scale: &mut OrthoScale,
    proj_mode: &ProjMode,
    cam_q: &mut Query<&mut Projection, With<MainCamera>>,
) {
    let corners = data.cell_corners();
    let mut cmin = Vec3::splat(f32::MAX);
    let mut cmax = Vec3::splat(f32::MIN);
    for c in &corners {
        cmin = cmin.min(*c);
        cmax = cmax.max(*c);
    }
    // slab/vacuum displays wrap their boundary-sharing copies into the
    // drawn in-plane cell ([0,1] on each in-plane axis), so the fit
    // region is the stored cell itself — no block extension needed.
    let center = (cmin + cmax) * 0.5;
    let scale = ((cmax - cmin).length() * 1.3).max(5.0);
    cam_state.focus = center;
    cam_state.radius = scale;
    cam_init.0 = CameraState { focus: center, radius: scale, rot: cam_state.rot };
    ortho_scale.0 = scale;
    if let Ok(mut proj) = cam_q.get_single_mut() {
        if *proj_mode == ProjMode::Orthographic {
            *proj = ortho_projection(scale);
        }
    }
}

fn apply_slab_system(
    mut slab_state: ResMut<SlabState>,
    mut bond_edit: ResMut<BondEdit>,
    mut crystal: ResMut<CrystalStore>,
    mut cam_state: ResMut<CameraState>,
    mut cam_init: ResMut<CameraInit>,
    mut ortho_scale: ResMut<OrthoScale>,
    proj_mode: Res<ProjMode>,
    mut cam_q: Query<&mut Projection, With<MainCamera>>,
) {
    if !slab_state.req_slab {
        return;
    }
    slab_state.req_slab = false;
    slab_state.error.clear();
    let inputs = match parsed_slab_inputs(&slab_state) {
        Some(i) => i,
        None => {
            slab_state.error = "Invalid Miller indices, position (integers; Å) or U/V (i j k) vectors".into();
            return;
        }
    };
    let (h, k, l, s, u_vec, v_vec) = inputs;
    if h == 0 && k == 0 && l == 0 {
        slab_state.error = "Miller indices are all zero".into();
        return;
    }
    let params = slab::SlabParams {
        h, k, l,
        start_ang: s,
        thickness_ang: slab_state.thickness,
        u: slab_state.u,
        v: slab_state.v,
        basis: slab_state.basis,
        orth_idx: slab_state.orth_idx,
        u_vec,
        v_vec,
    };
    match slab::build_slab(&crystal.data, &params) {
        Ok(out) if out.atoms.len() <= MAX_SLAB_ATOMS => {
            slab_state.snapshot = Some(crystal.data.clone());
            note_bond_overrides_dropped(&crystal.data, &mut bond_edit);
            crystal.data = out;
            slab_state.rebuild = true;
            slab_state.preview_slab = false;
            slab_state.preview_vacuum = false;
            slab_state.preview_supercell = false;
            refit_camera_to_cell(
                &crystal.data, &mut cam_state, &mut cam_init, &mut ortho_scale, &proj_mode, &mut cam_q,
            );
            save_modified_structure(&crystal);
        }
        Ok(out) => {
            slab_state.error = format!(
                "Slab would contain {} atoms (> {} display limit)",
                out.atoms.len(), MAX_SLAB_ATOMS
            );
        }
        Err(e) => slab_state.error = e,
    }
}

/// Apply the requested vacuum layer (panel or CRYSTAL_VIEWER_AUTO_VACUUM).
fn apply_vacuum_system(
    mut slab_state: ResMut<SlabState>,
    mut bond_edit: ResMut<BondEdit>,
    mut crystal: ResMut<CrystalStore>,
    mut cam_state: ResMut<CameraState>,
    mut cam_init: ResMut<CameraInit>,
    mut ortho_scale: ResMut<OrthoScale>,
    proj_mode: Res<ProjMode>,
    mut cam_q: Query<&mut Projection, With<MainCamera>>,
) {
    if !slab_state.req_vacuum {
        return;
    }
    slab_state.req_vacuum = false;
    slab_state.error.clear();
    let params = slab::VacuumParams {
        axis: slab_state.vac_axis,
        thickness_ang: slab_state.vac_thickness,
        both_sides: slab_state.vac_both,
        position: slab_state.vac_pos,
    };
    match slab::build_vacuum(&crystal.data, &params) {
        Ok(out) => {
            slab_state.snapshot = Some(crystal.data.clone());
            note_bond_overrides_dropped(&crystal.data, &mut bond_edit);
            crystal.data = out;
            slab_state.rebuild = true;
            slab_state.preview_vacuum = false;
            slab_state.preview_supercell = false;
            refit_camera_to_cell(
                &crystal.data, &mut cam_state, &mut cam_init, &mut ortho_scale, &proj_mode, &mut cam_q,
            );
            save_modified_structure(&crystal);
        }
        Err(e) => slab_state.error = e,
    }
}

/// Apply the requested supercell expansion (panel or
/// CRYSTAL_VIEWER_AUTO_SUPERCELL). Multiplies the current cell by
/// (sc_x, sc_y, sc_z) along a/b/c. On an in-plane (slab/vacuum) cell the
/// out-of-plane axis is locked to 1 — only the two in-plane directions
/// may be expanded (enforced in `slab::build_supercell`).
/// The merged box (internal edges gone) appears only after this apply;
/// the live preview keeps every original cell's own edges.
fn apply_supercell_system(
    mut slab_state: ResMut<SlabState>,
    mut bond_edit: ResMut<BondEdit>,
    mut crystal: ResMut<CrystalStore>,
    mut cam_state: ResMut<CameraState>,
    mut cam_init: ResMut<CameraInit>,
    mut ortho_scale: ResMut<OrthoScale>,
    proj_mode: Res<ProjMode>,
    mut cam_q: Query<&mut Projection, With<MainCamera>>,
) {
    if !slab_state.req_supercell {
        return;
    }
    slab_state.req_supercell = false;
    slab_state.error.clear();
    let params = slab::SupercellParams {
        x: slab_state.sc_x,
        y: slab_state.sc_y,
        z: slab_state.sc_z,
    };
    match slab::build_supercell(&crystal.data, &params) {
        Ok(out) if out.atoms.len() <= MAX_SLAB_ATOMS => {
            slab_state.snapshot = Some(crystal.data.clone());
            note_bond_overrides_dropped(&crystal.data, &mut bond_edit);
            crystal.data = out;
            slab_state.rebuild = true;
            slab_state.preview_supercell = false;
            slab_state.preview_slab = false;
            slab_state.preview_vacuum = false;
            refit_camera_to_cell(
                &crystal.data, &mut cam_state, &mut cam_init, &mut ortho_scale, &proj_mode, &mut cam_q,
            );
            save_modified_structure(&crystal);
        }
        Ok(out) => {
            slab_state.error = format!(
                "Supercell would contain {} atoms (> {} display limit)",
                out.atoms.len(), MAX_SLAB_ATOMS
            );
        }
        Err(e) => slab_state.error = e,
    }
}

/// Live ghost preview of the requested supercell: every ORIGINAL cell
/// keeps its own box edges (12 for plain structures, the 4 in-plane
/// edges for slab/vacuum) and the atom display matches what the
/// confirmed apply would show — stored atoms tiled into the merged box
/// PLUS face/edge/corner equivalents on the box boundary (the same
/// display gate as [`CrystalData::display_positions`]). Only "Apply"
/// merges the boxes into one (the internal edges vanish with the
/// structure rebuild). The preview grid is capped at 512 cells to keep
/// the ghost scene light.
fn supercell_preview_system(
    mut commands: Commands,
    slab_state: Res<SlabState>,
    crystal: Res<CrystalStore>,
    mut meshes: ResMut<Assets<Mesh>>,
    mut materials: ResMut<Assets<StandardMaterial>>,
    preview_query: Query<Entity, With<SupercellPreviewMarker>>,
    sphere: Res<CachedSphere>,
) {
    let show = slab_state.preview_supercell;
    let changed = slab_state.is_changed() || crystal.is_changed();
    if !show || !changed {
        if !show && !preview_query.is_empty() {
            for e in preview_query.iter() {
                commands.entity(e).despawn();
            }
        }
        return;
    }
    for e in preview_query.iter() {
        commands.entity(e).despawn();
    }
    let data = &crystal.data;
    if data.atoms.is_empty() {
        return;
    }
    let nx = slab_state.sc_x.max(1).min(8);
    let ny = slab_state.sc_y.max(1).min(8);
    let nz = slab_state.sc_z.max(1).min(8);
    if (nx * ny * nz) as usize > 512 {
        // above the preview cap: skip the ghost scene (Apply is still
        // allowed up to MAX_SLAB_ATOMS)
        return;
    }
    let [va, vb, vc] = data.lattice.to_vectors();
    let corners = data.cell_corners();
    let edges = data.display_box_edges();

    // Per-original-cell box edges (yellow, so they read against the
    // gray structure box): the whole point of the preview is that each
    // original cell shows its own edges until the apply merges them.
    let box_mat = materials.add(StandardMaterial {
        base_color: Color::srgba(0.95, 0.85, 0.3, 0.6),
        alpha_mode: AlphaMode::Blend,
        unlit: true,
        depth_bias: 5.0,
        ..default()
    });
    for i in 0..nx {
        for j in 0..ny {
            for k in 0..nz {
                let t = va * i as f32 + vb * j as f32 + vc * k as f32;
                for (a, b) in &edges {
                    let s = corners[*a] + t;
                    let e = corners[*b] + t;
                    let mid = (s + e) * 0.5;
                    let dir = (e - s).normalize_or_zero();
                    let len = s.distance(e);
                    commands.spawn((
                        Mesh3d(meshes.add(Cuboid::new(0.05, 0.05, len.max(0.02)))),
                        MeshMaterial3d(box_mat.clone()),
                        Transform::from_translation(mid)
                            .with_rotation(Quat::from_rotation_arc(Vec3::Z, dir)),
                        SupercellPreviewMarker,
                    ));
                }
            }
        }
    }

    // Render exactly what the confirmed supercell would show: the tiled
    // copies PLUS the face/edge/corner equivalents on the merged-box
    // boundary (same display gate as the post-apply view).  This makes
    // the preview a true WYSIWYG of "Apply supercell".
    let sc_params = slab::SupercellParams { x: nx, y: ny, z: nz };
    if let Ok(previewed) = slab::build_supercell(data, &sc_params) {
        let (positions, parents, _offsets) = previewed.display_positions();
        let mut mats: Vec<(String, Handle<StandardMaterial>)> = Vec::new();
        for (pos, &parent_idx) in positions.iter().zip(parents.iter()) {
            let el = &previewed.atoms[parent_idx].element;
            let handle = match mats.iter().find(|(name, _)| name == el) {
                Some((_, h)) => h.clone(),
                None => {
                    let h = materials.add(StandardMaterial {
                        base_color: resources::element_color(el),
                        metallic: 0.2,
                        perceptual_roughness: 0.5,
                        ..default()
                    });
                    mats.push((el.clone(), h.clone()));
                    h
                }
            };
            commands.spawn((
                Mesh3d(sphere.0.clone()),
                MeshMaterial3d(handle),
                Transform::from_translation(*pos),
                SupercellPreviewMarker,
            ));
        }
    }
}

/// Restore the pre-slab/vacuum structure.
fn apply_reset_system(
    mut slab_state: ResMut<SlabState>,
    mut crystal: ResMut<CrystalStore>,
    mut bond_edit: ResMut<BondEdit>,
    mut cam_state: ResMut<CameraState>,
    mut cam_init: ResMut<CameraInit>,
    mut ortho_scale: ResMut<OrthoScale>,
    proj_mode: Res<ProjMode>,
    mut cam_q: Query<&mut Projection, With<MainCamera>>,
) {
    if !slab_state.req_reset {
        return;
    }
    slab_state.req_reset = false;
    slab_state.error.clear();
    let Some(snap) = slab_state.snapshot.take() else {
        return;
    };
    crystal.data = snap;
    slab_state.rebuild = true;
    // The snapshot is the complete pre-apply state, including the hand-made
    // bond overrides that existed before the slab/vacuum/supercell apply (the
    // apply itself drops them because the atom list was rewritten).
    bond_edit.first = None;
    bond_edit.pending = None;
    let restored = crystal.data.manual_bonds.len() + crystal.data.removed_bonds.len();
    bond_edit.status = if restored > 0 {
        format!("structure reset — restored {} hand-made bond override(s)", restored)
    } else {
        "structure reset".to_string()
    };
    slab_state.preview_slab = false;
    slab_state.preview_vacuum = false;
    slab_state.preview_supercell = false;
    refit_camera_to_cell(
        &crystal.data, &mut cam_state, &mut cam_init, &mut ortho_scale, &proj_mode, &mut cam_q,
    );
    save_modified_structure(&crystal);
}

/// (Re)spawn all structure entities: atoms, bonds, cell edges, axes.
/// Despawns the previous generation (incl. slab-preview boxes) first.
fn rebuild_structure_entities(
    commands: &mut Commands,
    meshes: &mut ResMut<Assets<Mesh>>,
    materials: &mut ResMut<Assets<StandardMaterial>>,
    query: &mut Query<Entity, Or<(With<AtomMarker>, With<BondMarker>, With<CellMarker>, With<CellAxes>, With<SlabPreviewMarker>, With<SupercellPreviewMarker>)>>,
    sphere: &CachedSphere,
    data: &CrystalData,
    render_settings: &RenderSettings,
    picking: &mut PickingState,
    offsets: &mut ImageOffsets,
    atom_info: &mut AtomInfo,
    lattice: &mut LatticeData,
    show_bonds: bool,
) {
    for e in query.iter() {
        commands.entity(e).despawn();
    }

    let (positions, parent_indices, image_offsets) = data.display_positions();
    let corners = data.cell_corners();
    let edges = data.display_box_edges(); // slab/vacuum: 4 in-plane edges only
    let n = positions.len();

    lattice.vecs = data.lattice.to_vectors();
    lattice.inv = data.lattice.inverse_vectors();
    spawn_cell_axes(commands, meshes, materials, lattice);

    let mut handles = Vec::with_capacity(n);
    let mut entities = Vec::with_capacity(n);
    for (i, pos) in positions.iter().enumerate() {
        let parent = parent_indices[i];
        let el = &data.atoms[parent].element;
        let color = resources::element_color(el);
        let mat_handle = materials.add(StandardMaterial {
            base_color: color,
            metallic: render_settings.atom_metallic,
            perceptual_roughness: render_settings.atom_roughness,
            ..default()
        });
        let entity = commands.spawn((
            Mesh3d(sphere.0.clone()),
            MeshMaterial3d(mat_handle.clone()),
            Transform::from_translation(*pos),
            AtomMarker,
        )).id();
        handles.push(mat_handle);
        entities.push(entity);
    }

    let bond_mat = materials.add(StandardMaterial {
        base_color: Color::srgba(0.65, 0.65, 0.65, 0.5),
        alpha_mode: AlphaMode::Blend, ..default()
    });
    // Keep the current bond visibility across rebuilds — otherwise adding a
    // bond (or any slab/vacuum/supercell apply) would silently hide bonds.
    let bond_vis = if show_bonds { Visibility::Inherited } else { Visibility::Hidden };
    spawn_structure_bonds(commands, meshes, &bond_mat, data, &positions, &parent_indices,
                          &image_offsets, bond_vis);

    let edge_mat = materials.add(StandardMaterial {
        base_color: Color::srgba(0.4, 0.4, 0.4, 0.35),
        alpha_mode: AlphaMode::Blend, ..default()
    });
    for (a, b) in edges {
        let s = corners[a];
        let e = corners[b];
        let mid = (s + e) * 0.5;
        let dir = (e - s).normalize_or_zero();
        let len = s.distance(e);
        commands.spawn((
            Mesh3d(meshes.add(Cuboid::new(0.04, 0.04, len))),
            MeshMaterial3d(edge_mat.clone()),
            Transform::from_translation(mid).with_rotation(Quat::from_rotation_arc(Vec3::Z, dir)),
            CellMarker,
        ));
    }

    *picking = PickingState::new(positions, handles, entities, parent_indices);
    *offsets = ImageOffsets(image_offsets);

    let elements: Vec<String> = data.atoms.iter().map(|a| a.element.clone()).collect();
    let labels: Vec<String> = data.atoms.iter().enumerate()
        .map(|(_i, a)| if a.label.is_empty() { a.element.clone() } else { a.label.clone() })
        .collect();
    let radii: Vec<f32> = elements.iter().map(|el| resources::covalent_radius(el)).collect();
    *atom_info = AtomInfo::new(elements, labels, radii);
}

/// Full entity rebuild, driven by the one-shot `rebuild` flag.
fn rebuild_structure_system(
    mut commands: Commands,
    mut meshes: ResMut<Assets<Mesh>>,
    mut materials: ResMut<Assets<StandardMaterial>>,
    mut slab_state: ResMut<SlabState>,
    crystal: Res<CrystalStore>,
    render_settings: Res<RenderSettings>,
    mut structure_query: Query<Entity, Or<(With<AtomMarker>, With<BondMarker>, With<CellMarker>, With<CellAxes>, With<SlabPreviewMarker>, With<SupercellPreviewMarker>)>>,
    sphere: Res<CachedSphere>,
    mut lattice: ResMut<LatticeData>,
    mut picking: ResMut<PickingState>,
    mut offsets: ResMut<ImageOffsets>,
    mut atom_info: ResMut<AtomInfo>,
    display: Res<DisplayMode>,
) {
    if !slab_state.rebuild {
        return;
    }
    slab_state.rebuild = false;
    rebuild_structure_entities(
        &mut commands, &mut meshes, &mut materials, &mut structure_query,
        &sphere, &crystal.data, &render_settings,
        &mut picking, &mut offsets, &mut atom_info, &mut lattice,
        display.show_bonds,
    );
}

/// Apply a completed bond-edit click pair (from `click_pick`), or a UI clear
/// request: update the structure's `manual_bonds` / `removed_bonds`, turn bond
/// display on, rebuild the meshes and auto-save the JSON.
fn apply_bond_edit_system(
    mut bond_edit: ResMut<BondEdit>,
    crystal: Option<ResMut<CrystalStore>>,
    mut slab_state: ResMut<SlabState>,
    mut display: ResMut<DisplayMode>,
) {
    let pending = bond_edit.pending.take();
    let clear = std::mem::take(&mut bond_edit.clear_requested);
    if pending.is_none() && !clear { return; }
    let Some(mut crystal) = crystal else {
        bond_edit.status = "no structure loaded".to_string();
        return;
    };

    if clear {
        clear_bond_overrides(&mut crystal.data, &mut bond_edit);
    }
    let data = &mut crystal.data;
    if let Some((a, b)) = pending {
        if a.parent >= data.atoms.len()
            || b.parent >= data.atoms.len()
            || bond_end_same_image(&a, &b)
        {
            bond_edit.status = "invalid atom pair".to_string();
            return;
        }
        data.normalize_bond_offsets();
        let k = bond_pair(a.parent, b.parent);
        let pair_label = format!("{}#{} — {}#{}",
            data.atoms[a.parent].element, a.parent,
            data.atoms[b.parent].element, b.parent);
        if bond_edit.mode == 2 {
            // Remove: prefer the exact clicked image pair; otherwise fall back
            // to a legacy parent-level entry for the same parent pair. Only
            // when no hand-made bond exists is the pair recorded as a
            // suppression for the future automatic bond generator.
            let idx = find_manual_bond_exact(data, &a, &b)
                .or_else(|| find_legacy_manual_bond(data, &a, &b));
            if let Some(idx) = idx {
                data.manual_bonds.remove(idx);
                data.manual_bond_offsets.remove(idx);
                bond_edit.status = format!("bond removed: {}", pair_label);
            } else {
                if !data.removed_bonds.iter().any(|p| bond_pair(p[0], p[1]) == k) {
                    data.removed_bonds.push([a.parent, b.parent]);
                }
                bond_edit.status = format!(
                    "no hand-made bond {}; pair suppressed for future auto bonds", pair_label);
            }
        } else {
            // Add: drop any parent-level suppression. Keep the image identity
            // of both clicked endpoints.
            data.removed_bonds.retain(|p| bond_pair(p[0], p[1]) != k);
            if find_manual_bond_exact(data, &a, &b).is_some() {
                bond_edit.status = format!("bond already exists: {}", pair_label);
            } else if let Some(idx) = find_legacy_manual_bond(data, &a, &b) {
                // Upgrade a legacy parent-level entry to the clicked images so
                // it does not keep floating at the old closest-pair position.
                let stored = data.manual_bonds[idx];
                let offs = if stored[0] == a.parent && stored[1] == b.parent {
                    [a.offset, b.offset]
                } else {
                    [b.offset, a.offset]
                };
                data.manual_bond_offsets[idx] = Some(offs);
                bond_edit.status = format!("bond added: {}", pair_label);
            } else {
                data.manual_bonds.push([a.parent, b.parent]);
                data.manual_bond_offsets.push(Some([a.offset, b.offset]));
                bond_edit.status = format!("bond added: {}", pair_label);
            }
        }
    }
    data.modified = true;
    // Only hand-made bonds are drawn, so revealing bonds cannot flood the view
    // with an automatically detected set.
    display.show_bonds = true;
    slab_state.rebuild = true;
    save_modified_structure(&crystal);
}

/// Orient a box so its local x/y/z axes follow (ap, bp, n).
fn align_to_basis(ap: Vec3, bp: Vec3, n: Vec3) -> Quat {
    let m = Mat3::from_cols(
        ap.normalize_or_zero(),
        bp.normalize_or_zero(),
        n.normalize_or_zero(),
    );
    Quat::from_mat3(&m)
}

fn spawn_preview_box(
    commands: &mut Commands,
    meshes: &mut ResMut<Assets<Mesh>>,
    materials: &mut ResMut<Assets<StandardMaterial>>,
    size: Vec3,
    center: Vec3,
    basis: (Vec3, Vec3, Vec3),
    rgba: [f32; 4],
) {
    let mat = materials.add(StandardMaterial {
        base_color: Color::srgba(rgba[0], rgba[1], rgba[2], rgba[3]),
        alpha_mode: AlphaMode::Blend,
        unlit: true,
        depth_bias: 5.0,
        ..default()
    });
    let rot = align_to_basis(basis.0, basis.1, basis.2);
    commands.spawn((
        Mesh3d(meshes.add(Cuboid::new(size.x.max(0.02), size.y.max(0.02), size.z.max(0.02)))),
        MeshMaterial3d(mat),
        Transform::from_translation(center).with_rotation(rot),
        SlabPreviewMarker,
    ));
}

/// Ghost boxes: cut plane + slab region + vacuum region.
fn slab_preview_system(
    mut commands: Commands,
    slab_state: Res<SlabState>,
    crystal: Res<CrystalStore>,
    mut meshes: ResMut<Assets<Mesh>>,
    mut materials: ResMut<Assets<StandardMaterial>>,
    preview_query: Query<Entity, With<SlabPreviewMarker>>,
) {
    let show = slab_state.preview_slab || slab_state.preview_vacuum;
    let changed = slab_state.is_changed() || crystal.is_changed();
    if !show || !changed {
        if !show && !preview_query.is_empty() {
            for e in preview_query.iter() {
                commands.entity(e).despawn();
            }
        }
        return;
    }
    for e in preview_query.iter() {
        commands.entity(e).despawn();
    }
    let data = &crystal.data;
    let [va, vb, vc] = data.lattice.to_vectors();

    if slab_state.preview_slab {
        if let Some(params) = slab_params_from_state(&slab_state) {
            let s = params.start_ang;
            if let Some((ap, bp, n_hat, d_hkl, _used)) = slab::inplane_basis_params(data, &params) {
                let t_eff = if slab_state.thickness > 0.0 {
                    slab_state.thickness
                } else {
                    3.0 * d_hkl
                };
                let mid_plane = 0.5 * (ap + bp);
                // Cut plane at s
                spawn_preview_box(
                    &mut commands, &mut meshes, &mut materials,
                    Vec3::new(ap.length(), bp.length(), 0.05),
                    mid_plane + s * n_hat,
                    (ap, bp, n_hat),
                    [1.0, 0.9, 0.2, 0.4],
                );
                // Slab region [s, s+T)
                spawn_preview_box(
                    &mut commands, &mut meshes, &mut materials,
                    Vec3::new(ap.length(), bp.length(), t_eff),
                    mid_plane + (s + t_eff * 0.5) * n_hat,
                    (ap, bp, n_hat),
                    [0.3, 0.6, 1.0, 0.12],
                );
            }
        }
    }

    if slab_state.preview_vacuum && slab_state.vac_thickness > 0.0 {
        let v = slab_state.vac_thickness;
        let ax = slab_state.vac_axis;
        let eff_pos = if slab_state.vac_pos > 0.0 {
            slab_state.vac_pos
        } else if slab_state.vac_both {
            0.5
        } else {
            0.0
        };
        let vac_both = (eff_pos - 0.5).abs() < 0.01;
        let boxes: Vec<(Vec3, Vec3)> = if ax == 1 {
            let center = Vec3::new(va.length() + v * 0.5, 0.0, 0.0) + 0.5 * (vb + vc);
            let b = Vec3::new(va.length() + v, vb.length(), vc.length());
            if vac_both {
                vec![
                    (b, center),
                    (Vec3::new(v * 0.5, vb.length(), vc.length()),
                     Vec3::new(-v * 0.25, 0.0, 0.0) + 0.5 * (vb + vc)),
                ]
            } else {
                vec![(b, center)]
            }
        } else if ax == 2 {
            let center = 0.5 * (va + vc) + Vec3::new(0.0, vb.length() + v * 0.5, 0.0);
            let b = Vec3::new(va.length(), vb.length() + v, vc.length());
            if vac_both {
                vec![
                    (b, center),
                    (Vec3::new(va.length(), v * 0.5, vc.length()),
                     0.5 * (va + vc) + Vec3::new(0.0, -v * 0.25, 0.0)),
                ]
            } else {
                vec![(b, center)]
            }
        } else {
            let center = 0.5 * (va + vb) + Vec3::new(0.0, 0.0, vc.length() + v * 0.5);
            let b = Vec3::new(va.length(), vb.length(), vc.length() + v);
            if vac_both {
                vec![
                    (b, center),
                    (Vec3::new(va.length(), vb.length(), v * 0.5),
                     0.5 * (va + vb) + Vec3::new(0.0, 0.0, -v * 0.25)),
                ]
            } else {
                vec![(b, center)]
            }
        };
        for (size, center) in boxes {
            let basis = match ax {
                1 => (vb, vc, va),
                2 => (va, vc, vb),
                _ => (va, vb, vc),
            };
            spawn_preview_box(
                &mut commands, &mut meshes, &mut materials,
                size, center, basis,
                [0.85, 0.85, 0.85, 0.15],
            );
        }
    }
}

/// Headless E2E hooks:
/// CRYSTAL_VIEWER_AUTO_SLAB="h,k,l,s,T[,u,v,basis,orth]"
///   (basis: 0=primitive, 1=orthogonal, 2=conventional)
/// CRYSTAL_VIEWER_AUTO_SLAB_UV="ui,uj,uk,vi,vj,vk"
///   MS-style explicit in-plane vectors, e.g. "0,1,0,0,0,1" = the
///   (100)-plane conventional U=(0 1 0), V=(0 0 1)
/// CRYSTAL_VIEWER_AUTO_VACUUM="axis,V,both[,pos]"
/// CRYSTAL_VIEWER_AUTO_POPUP="slab"|"vacuum"|"off" (open the settings popup)
/// — fire once at 4 s.
fn auto_slab_system(
    mut slab_state: ResMut<SlabState>,
    time: Res<Time>,
    mut fired: Local<bool>,
    mut t: Local<f32>,
) {
    if *fired {
        return;
    }
    *t += time.delta_secs();
    if *t < 4.0 {
        return;
    }
    *fired = true;
    if let Ok(spec) = env::var("CRYSTAL_VIEWER_AUTO_SLAB") {
        let parts: Vec<&str> = spec.split(',').collect();
        if parts.len() >= 3 {
            slab_state.h_str = parts[0].trim().to_string();
            slab_state.k_str = parts[1].trim().to_string();
            slab_state.l_str = parts[2].trim().to_string();
            if parts.len() > 3 {
                slab_state.start_str = parts[3].trim().to_string();
            }
            if parts.len() > 4 {
                slab_state.thickness = parts[4].trim().parse().unwrap_or(0.0);
            }
            if parts.len() > 5 {
                slab_state.u = parts[5].trim().parse().unwrap_or(1).max(1);
            }
            if parts.len() > 6 {
                slab_state.v = parts[6].trim().parse().unwrap_or(1).max(1);
            }
            if parts.len() > 7 {
                slab_state.basis = InPlaneBasis::from_u8(parts[7].trim().parse().unwrap_or(0));
            }
            if parts.len() > 8 {
                slab_state.orth_idx = parts[8].trim().parse().unwrap_or(0);
            }
            slab_state.req_slab = true;
            slab_state.uv_mode = 0; // AUTO_SLAB drives the integer U/V form
            eprintln!("[viewer] E2E: auto slab {}", spec);
        }
    }
    // CRYSTAL_VIEWER_AUTO_SLAB_UV="ui,uj,uk,vi,vj,vk" — MS-style explicit
    // in-plane vectors (paired with AUTO_SLAB; overrides basis × U/V).
    if let Ok(spec) = env::var("CRYSTAL_VIEWER_AUTO_SLAB_UV") {
        let parts: Vec<&str> = spec.split(',').collect();
        if parts.len() == 6 {
            slab_state.u_vec_str = parts[0..3].join(" ");
            slab_state.v_vec_str = parts[3..6].join(" ");
            slab_state.uv_mode = 1; // AUTO_SLAB_UV drives the explicit-vector form
            eprintln!("[viewer] E2E: auto slab U/V vectors {}", spec);
        } else {
            eprintln!("[viewer] E2E: AUTO_SLAB_UV expects 6 ints, got: {}", spec);
        }
    }
    // CRYSTAL_VIEWER_AUTO_UV_MODE=0|1 — set the slab popup's U/V definition
    // mode for headless verification (0 = integer × basis, 1 = vector (i j k)).
    if let Ok(spec) = env::var("CRYSTAL_VIEWER_AUTO_UV_MODE") {
        slab_state.uv_mode = spec.trim().parse().unwrap_or(0);
        eprintln!("[viewer] E2E: auto uv_mode = {}", slab_state.uv_mode);
    }
    // CRYSTAL_VIEWER_AUTO_POPUP="slab"|"vacuum"|"supercell" — open the
    // settings popup (for offscreen-render verification of the popups).
    if let Ok(spec) = env::var("CRYSTAL_VIEWER_AUTO_POPUP") {
        match spec.trim() {
            "slab" => {
                slab_state.slab_open = true;
                eprintln!("[viewer] E2E: auto popup slab");
            }
            "vacuum" => {
                slab_state.vacuum_open = true;
                eprintln!("[viewer] E2E: auto popup vacuum");
            }
            "supercell" => {
                slab_state.supercell_open = true;
                eprintln!("[viewer] E2E: auto popup supercell");
            }
            "off" => {} // explicit no-op
            _ => eprintln!(
                "[viewer] E2E: AUTO_POPUP must be 'slab', 'vacuum', 'supercell' or 'off': {}",
                spec
            ),
        }
    }
    // CRYSTAL_VIEWER_AUTO_SUPERCELL="x,y,z[,preview]" — confirmed
    // supercell apply (or stay in the live preview state when the 4th
    // token is "preview"; the structure is NOT modified then).
    if let Ok(spec) = env::var("CRYSTAL_VIEWER_AUTO_SUPERCELL") {
        let parts: Vec<&str> = spec.split(',').collect();
        if parts.len() >= 3 {
            slab_state.sc_x = parts[0].trim().parse().unwrap_or(1).max(1);
            slab_state.sc_y = parts[1].trim().parse().unwrap_or(1).max(1);
            slab_state.sc_z = parts[2].trim().parse().unwrap_or(1).max(1);
            if parts.len() > 3 && parts[3].trim() == "preview" {
                slab_state.preview_supercell = true;
                slab_state.supercell_open = true;
                eprintln!("[viewer] E2E: auto supercell PREVIEW {} (structure untouched)", spec);
            } else {
                slab_state.req_supercell = true;
                eprintln!("[viewer] E2E: auto supercell {}", spec);
            }
        } else {
            eprintln!("[viewer] E2E: AUTO_SUPERCELL expects x,y,z[,preview], got: {}", spec);
        }
    }
    if let Ok(spec) = env::var("CRYSTAL_VIEWER_AUTO_VACUUM") {
        let parts: Vec<&str> = spec.split(',').collect();
        if parts.len() >= 2 {
            slab_state.vac_axis = parts[0].trim().parse().unwrap_or(3);
            slab_state.vac_thickness = parts[1].trim().parse().unwrap_or(15.0);
            if parts.len() > 2 {
                slab_state.vac_both = parts[2].trim() == "1";
            }
            if parts.len() > 3 {
                slab_state.vac_pos = parts[3].trim().parse().unwrap_or(0.0);
            }
            slab_state.req_vacuum = true;
            eprintln!("[viewer] E2E: auto vacuum {}", spec);
        }
    }
}

fn ply_export_key_system(
    keys: Res<ButtonInput<KeyCode>>,
    mut contexts: EguiContexts,
    cube: Option<Res<CubeResource>>,
    pes3d_state: Option<Res<Pes3dState>>,
    mut render_settings: ResMut<RenderSettings>,
) {
    // E key → PLY export, only in migration mode (mode 8) with a cube.
    if cube.is_none() {
        return;
    }
    let mig_ok = pes3d_state
        .as_ref()
        .map(|p| p.has_energies && matches!(p.vis_mode, VisMode::Migration | VisMode::MigrationRaw))
        .unwrap_or(false);
    if !mig_ok {
        return;
    }
    let ui_idle = contexts.try_ctx_mut().is_some_and(|c| !c.wants_keyboard_input());
    if ui_idle && keys.just_pressed(KeyCode::KeyE) {
        render_settings.request_ply = true;
    }
}

fn setup(
    mut commands: Commands, mut meshes: ResMut<Assets<Mesh>>,
    mut images: ResMut<Assets<Image>>,
    mut materials: ResMut<Assets<StandardMaterial>>,
    mut vol_materials: ResMut<Assets<VolumeMaterial>>, crystal_path: Res<CrystalPath>,
    render_settings: Res<RenderSettings>,
) {
    // ── Cube file detection ──
    let cube_opt: Option<CubeData> = if is_cube(&crystal_path.0) {
        match parse_cube(&crystal_path.0) {
            Ok(cd) => { println!("Loaded cube: {}x{}x{} grid", cd.nx, cd.ny, cd.nz); Some(cd) }
            Err(e) => { eprintln!("Cube parse error: {}", e); None }
        }
    } else { None };

    // ── 2D PES from cube (nz==1) → convert to PesData ──
    let pes_from_cube: Option<PesData> = cube_opt.as_ref()
        .and_then(|c| if c.is_pes_2d() { PesData::from_cube(c).ok() } else { None });

    let data = if let Some(ref cube) = cube_opt {
        if cube.is_pes_2d() {
            // 2D PES cube: exclude mobile atom from structure rendering
            let mobile_idx = cube.pes_meta.as_ref().and_then(|m| m.mobile_idx).unwrap_or(0);
            crystal_data_from_pes_cube(cube, mobile_idx)
        } else {
            crystal_data_from_cube(cube)
        }
    } else if crystal_path.0.is_empty() {
        default_cu_fcc()
    } else {
        CrystalData::from_json(&crystal_path.0).unwrap_or_else(|e| {
            eprintln!("Failed to load {}: {}. Using Cu FCC.", crystal_path.0, e);
            default_cu_fcc()
        })
    };

    let (positions, parent_indices, image_offsets) = data.display_positions();
    let center = data.center();
    let corners = data.cell_corners();
    let edges = data.display_box_edges(); // slab/vacuum: 4 in-plane edges only
    let n = positions.len();

    let lattice = LatticeData {
        vecs: data.lattice.to_vectors(),
        inv: data.lattice.inverse_vectors(),
    };
    spawn_cell_axes(&mut commands, &mut meshes, &mut materials, &lattice);
    commands.insert_resource(lattice);

    let sphere = meshes.add(uv_sphere(0.5, 32, 32));
    commands.insert_resource(CachedSphere(sphere.clone()));
    let mut handles = Vec::with_capacity(n);
    let mut entities = Vec::with_capacity(n);

    for (i, pos) in positions.iter().enumerate() {
        let parent = parent_indices[i];
        let el = &data.atoms[parent].element;
        let color = resources::element_color(el);
        let mat_handle = materials.add(StandardMaterial {
            base_color: color,
            metallic: render_settings.atom_metallic,
            perceptual_roughness: render_settings.atom_roughness,
            ..default()
        });
        let entity = commands.spawn((
            Mesh3d(sphere.clone()), MeshMaterial3d(mat_handle.clone()),
            Transform::from_translation(*pos), AtomMarker,
        )).id();
        handles.push(mat_handle);
        entities.push(entity);
    }

    // Bonds
    let bond_mat = materials.add(StandardMaterial {
        base_color: Color::srgba(0.65, 0.65, 0.65, 0.5),
        alpha_mode: AlphaMode::Blend, ..default()
    });
    spawn_structure_bonds(&mut commands, &mut meshes, &bond_mat, &data, &positions, &parent_indices,
                          &image_offsets, Visibility::Inherited);

    // Cell edges
    let edge_mat = materials.add(StandardMaterial {
        base_color: Color::srgba(0.4, 0.4, 0.4, 0.35),
        alpha_mode: AlphaMode::Blend, ..default()
    });
    for (a, b) in edges {
        let s = corners[a]; let e = corners[b];
        let mid = (s + e) * 0.5; let dir = (e - s).normalize_or_zero(); let len = s.distance(e);
        commands.spawn((
            Mesh3d(meshes.add(Cuboid::new(0.04, 0.04, len))),
            MeshMaterial3d(edge_mat.clone()),
            Transform::from_translation(mid).with_rotation(Quat::from_rotation_arc(Vec3::Z, dir)),
            CellMarker,
        ));
    }

    commands.insert_resource(PickingState::new(positions.clone(), handles, entities, parent_indices.clone()));
    commands.insert_resource(ImageOffsets(image_offsets));

    // Store crystal data + path for auto-save on modification
    commands.insert_resource(CrystalStore {
        data: data.clone(),
        json_path: crystal_path.0.clone(),
    });
    commands.insert_resource(MoveState { step: 0.5 });
    commands.insert_resource(AddAtomState::default());

    // Atom metadata for UI
    let elements: Vec<String> = data.atoms.iter().map(|a| a.element.clone()).collect();
    let labels: Vec<String> = data.atoms.iter().enumerate()
        .map(|(_i, a)| if a.label.is_empty() { a.element.clone() } else { a.label.clone() })
        .collect();
    let radii: Vec<f32> = elements.iter().map(|el| resources::covalent_radius(el)).collect();
    commands.insert_resource(AtomInfo::new(elements, labels, radii));
    // Only hand-made bonds exist now, so they are visible from the start (a
    // loaded JSON with manual_bonds shows them immediately; mode 2 still hides
    // bonds automatically). There is no keyboard bond toggle any more.
    commands.insert_resource(DisplayMode { mode: 1, show_bonds: true, show_cell: true, show_axes: false, show_atoms: true });

    // Crystal metadata for UI (strip .json extension from filename)
    let fname = if crystal_path.0.is_empty() {
        "Cu FCC (demo)".to_string()
    } else {
        let raw = std::path::Path::new(&crystal_path.0)
            .file_name().map(|n| n.to_string_lossy().to_string())
            .unwrap_or_else(|| crystal_path.0.clone());
        raw.strip_suffix(".json").map(|s| s.to_string()).unwrap_or(raw)
    };
    commands.insert_resource(CrystalMeta {
        filename: fname,
        a: data.lattice.a, b: data.lattice.b, c: data.lattice.c,
        alpha: data.lattice.alpha, beta: data.lattice.beta, gamma: data.lattice.gamma,
    });

    // Compute default ortho scale from cell bounding box
    let cell_corners = data.cell_corners();
    let mut cmin = Vec3::splat(f32::MAX);
    let mut cmax = Vec3::splat(f32::MIN);
    for c in &cell_corners {
        cmin = cmin.min(*c);
        cmax = cmax.max(*c);
    }
    let cell_diag = (cmax - cmin).length();
    let ortho_scale = (cell_diag * 1.3).max(5.0);

    // Init camera (orthographic by default, looking down Z at XY plane)
    let radius = ortho_scale;
    let initial_rot = Quat::IDENTITY;  // camera looks along -Z (top-down XY view)
    commands.insert_resource(CameraState { focus: center, radius, rot: initial_rot });
    commands.insert_resource(CameraInit(CameraState { focus: center, radius, rot: initial_rot }));
    commands.insert_resource(ProjMode::Orthographic);
    commands.insert_resource(OrthoScale(ortho_scale));

    // ── Phonon mode data: store state and spawn displacement arrows ──
    let phonon_state = if let Some(ref pm) = data.phonon_modes {
        println!("Phonon mode {}: freq={:.2} cm⁻¹, IR={:.4}, |p_m|={:.4}",
            pm.mode_index, pm.frequency, pm.ir_intensity, pm.mode_charge_norm);
        let state = PhononState {
            frequency: pm.frequency,
            ir_intensity: pm.ir_intensity,
            mode_charge_norm: pm.mode_charge_norm,
            mode_index: pm.mode_index,
            scale_factor: 1.0,
            show_arrows: true,
        };
        // Spawn displacement arrows
        spawn_phonon_arrows(&mut commands, &mut meshes, &mut materials, &data, pm, &positions, &parent_indices);
        Some(state)
    } else {
        None
    };
    // Always insert the resource (None if no phonon data)
    if let Some(ps) = phonon_state {
        commands.insert_resource(ps);
    }

    commands.spawn((
        DirectionalLight { illuminance: 8000.0, shadows_enabled: false, ..default() },
        Transform::default(), FollowCamera, KeyLight,
    ));
    commands.spawn((
        DirectionalLight { illuminance: 2000.0, ..default() },
        Transform::from_xyz(0.0, -5.0, 0.0).looking_at(center, Vec3::Y),
        FillLight,
    ));

    commands.spawn((
        Camera3d::default(),
        ortho_projection(ortho_scale),
        Transform::default(),
        MainCamera,
    ));

    // ── PES 2D surface mesh (from cube) ──
    if let Some(pes) = pes_from_cube.as_ref() {
        let e_range = pes.energy_range();
        if let Some((mesh, tex_image)) = pes.generate_surface(1.0) {
            let tex_handle = materials.add(StandardMaterial {
                base_color_texture: Some(images.add(tex_image)),
                alpha_mode: AlphaMode::Blend,
                unlit: true,
                ..default()
            });
            commands.spawn((
                Mesh3d(meshes.add(mesh)),
                MeshMaterial3d(tex_handle),
                PesSurface,
            ));
            println!("PES surface: {}×{} grid, {} energies, plane={}",
                pes.nx, pes.ny,
                if pes.has_energies { "with" } else { "no" },
                pes.plane);
        }

        commands.insert_resource(PesState {
            plane: pes.plane.clone(),
            nx: pes.nx,
            ny: pes.ny,
            e_min: e_range.map(|(min, _)| min).unwrap_or(0.0),
            e_max: e_range.map(|(_, max)| max).unwrap_or(0.0),
            scan_mode: pes.scan_mode.clone(),
            has_energies: pes.has_energies,
            show_surface: pes.has_energies,
            color_step: 0,
        });
        commands.insert_resource(PesDataResource((*pes).clone()));
    }

    // ── PES 3D surface mesh (isosurface + slice planes) — 3D cubes only ──
    if let Some(ref cube) = cube_opt {
        if cube.is_pes_2d() { /* handled by 2D surface above */ }
        else {
        let lattice = cube.to_lattice();
        let e_min = cube.field.iter().cloned().fold(f32::MAX, f32::min);
        let e_max = cube.field.iter().cloned().fold(f32::MIN, f32::max);
        // Default color mapping range: 5th–95th percentile of valid data.
        // The raw min/max range is dominated by a few outlier points (e.g. 0–3223 eV
        // with 91% of data in 400–500 eV), which makes the jet colormap render
        // almost everything blue. Percentiles give visible color variation.
        let c_min = energy_percentile(&cube.field, 0.05);
        let c_max = energy_percentile(&cube.field, 0.95);
        // Extract actual fractional range from cube metadata (fallback to [0,1])
        let frac_range = cube.pes_meta.as_ref()
            .and_then(|m| {
                let fx = m.fx_range.unwrap_or([0.0, 1.0]);
                let fy = m.fy_range.unwrap_or([0.0, 1.0]);
                let fz = m.fz_range.unwrap_or([0.0, 1.0]);
                Some([fx, fy, fz])
            })
            .unwrap_or([[0.0, 1.0], [0.0, 1.0], [0.0, 1.0]]);
        println!("PES 3D: {}x{}x{} grid, E=[{:.4}, {:.4}], {} atoms",
            cube.nx, cube.ny, cube.nz, e_min, e_max, cube.atoms.len());

        // Spawn volume proxy (mode 5) — custom ray-march material
        let vol_mesh = meshes.add(volume_proxy_mesh(&lattice));
        let vol_img = images.add(build_volume_texture(
            &cube.field, cube.nx, cube.ny, cube.nz, c_min, c_max));
        let vol_mat = vol_materials.add(VolumeMaterial {
            volume: vol_img,
            params: VolumeParams::default(),
        });
        commands.spawn((Mesh3d(vol_mesh), MeshMaterial3d(vol_mat), VolumeProxy, Visibility::Hidden));

        // Volume-mode ISO ref: median energy (window center in the dense band).
        // Isosurface mode gets the classic 15% point of the full range.
        let iso_value_vol = energy_percentile(&cube.field, 0.5);
        // Spawn MC isosurface
        let iso_value = e_min + 0.15 * (e_max - e_min);
        if let Some(mc_mesh) = marching_cubes_mesh(
            &cube.field, cube.nx, cube.ny, cube.nz,
            &frac_range, &lattice,
            iso_value, e_min, e_max,
            [0.0, 1.0], [0.0, 1.0], [0.0, 1.0],  // no clipping at startup
        ) {
            let solid_mat = materials.add(StandardMaterial {
                base_color: Color::srgba(0.3, 0.6, 1.0, 0.5),
                alpha_mode: AlphaMode::Blend,
                unlit: true,
                cull_mode: None,
                ..default()
            });
            commands.spawn((
                Mesh3d(meshes.add(mc_mesh)),
                MeshMaterial3d(solid_mat),
                IsoSurface,
            ));
        }

        // Spawn slice planes (hidden until VisMode::Slice)
        for (axis, pos) in [(2u8, 0.5f32), (1, 0.5), (0, 0.5)] {
            let sm = meshes.add(slice_plane_mesh(&lattice, axis, pos));
            let tex = generate_slice_texture(&cube.field, cube.nx, cube.ny, cube.nz, axis, pos, e_min, e_max, 1.0);
            let mat = materials.add(StandardMaterial {
                base_color_texture: Some(images.add(tex)),
                alpha_mode: AlphaMode::Blend, unlit: true, ..default()
            });
            commands.spawn((Mesh3d(sm), MeshMaterial3d(mat), SlicePlaneMesh, Visibility::Hidden));
        }

        commands.insert_resource(CubeResource(cube.clone()));
        let default_iso_step = (e_max - e_min) * 0.02;  // 2% of range as default
        commands.insert_resource(Pes3dState {
            nx: cube.nx, ny: cube.ny, nz: cube.nz,
            e_min, e_max,
            color_min: c_min, color_max: c_max,  // percentile-based default range
            clip_x: [0.0, 1.0], clip_y: [0.0, 1.0], clip_z: [0.0, 1.0],  // default: no clipping
            has_energies: true, has_expanded: false,
            show_surface: true, vis_mode: VisMode::Isosurface,
            color_clip: 1.0, iso_value,
            iso_step: default_iso_step,
            iso_material: IsoMaterial::SemiTransparent,
            // Mode 7: default center = first S atom (cage center if present)
            sphere_center_idx: cube.atoms.iter().position(|a| a.z == 16).unwrap_or(0),
            sphere_center_custom: [0.25, 0.25, 0.25],
            sphere_radius: 1.4,
            // Mode 8: migration window (relative eV); the migration surface is
            // the shell (inter-cage link = shell weld).
            mig_e_cap: 3.0, mig_show_shell: true,
            alpha_scale: 0.8, alpha_falloff: 0.25, vol_steps: 128,
            // Volume ISO ref starts at the data median so the band-pass window
            // sits in the dense energy band by default.
            vol_iso_ref: iso_value_vol,
            slice_axis: 2, slice_pos: 0.5,
            raw_topo: None,
        });
        } // end else (3D path)
    }

    if cube_opt.is_some() {
        println!("PES 3D mode: {} atoms. 4:iso 5:volume 6:slice 7:sphere 8:migration 9:migration-raw S:toggle -/+:iso [ ]:clip E:export", n);
    } else if pes_from_cube.is_some() {
        println!("PES 2D mode: {} atoms. Right-drag: rotate | Scroll: zoom | S: surface toggle.", n);
    } else {
        println!("Loaded {} atoms. Right-drag to rotate, scroll to zoom, click to select.", n);
    }
}

/// Build a cone mesh pointing along +Y (apex at top, base at origin)
fn cone_mesh(base_radius: f32, height: f32, segments: usize) -> Mesh {
    let mut positions = Vec::new();
    let mut normals = Vec::new();
    let mut indices = Vec::new();
    let apex = [0.0, height, 0.0];
    let base_y = 0.0;

    // Base center + ring vertices
    let base_center_idx = positions.len();
    positions.push([0.0, base_y, 0.0]);
    normals.push([0.0, -1.0, 0.0]);

    for s in 0..=segments {
        let angle = (s as f32 / segments as f32) * 2.0 * std::f32::consts::PI;
        let x = base_radius * angle.cos();
        let z = base_radius * angle.sin();
        positions.push([x, base_y, z]);
        // Side normal: outward perpendicular to cone surface
        let slant = base_radius.atan2(height);
        normals.push([angle.cos() * slant.cos(), slant.sin(), angle.sin() * slant.cos()]);
    }

    let apex_idx = positions.len();
    positions.push(apex);
    normals.push([0.0, 1.0, 0.0]);

    // Base disc (fan)
    for s in 0..segments {
        indices.push((base_center_idx + 1 + s) as u32);
        indices.push((base_center_idx + 1 + (s + 1) % segments) as u32);
        indices.push(base_center_idx as u32);
    }

    // Side triangles
    for s in 0..segments {
        indices.push((base_center_idx + 1 + s) as u32);
        indices.push((base_center_idx + 1 + (s + 1) % segments) as u32);
        indices.push(apex_idx as u32);
    }

    let mut mesh = Mesh::new(PrimitiveTopology::TriangleList, bevy::asset::RenderAssetUsages::default());
    mesh.insert_attribute(Mesh::ATTRIBUTE_POSITION, positions);
    mesh.insert_attribute(Mesh::ATTRIBUTE_NORMAL, normals);
    mesh.insert_indices(Indices::U32(indices));
    mesh
}

fn spawn_phonon_arrows(
    commands: &mut Commands,
    meshes: &mut ResMut<Assets<Mesh>>,
    materials: &mut ResMut<Assets<StandardMaterial>>,
    data: &CrystalData,
    pm: &PhononModesData,
    positions: &[Vec3],
    parent_indices: &[usize],
) {
    let shaft_r = 0.06;
    let head_r = 0.14;       // cone base radius
    let head_h = 0.35;       // cone height

    // Map each asymmetric atom to its first cell-image position
    let n_asym = data.atoms.len();
    let first_pos: Vec<Vec3> = (0..n_asym)
        .map(|p| parent_indices.iter().position(|&x| x == p)
            .map(|idx| positions[idx]).unwrap_or(Vec3::ZERO))
        .collect();

    let cone = meshes.add(cone_mesh(head_r, head_h, 16));

    for (i, disp) in pm.atom_displacements.iter().enumerate() {
        if i >= n_asym { break; }
        let mag = (disp.dx * disp.dx + disp.dy * disp.dy + disp.dz * disp.dz).sqrt();
        if mag < 1e-8 { continue; }

        let base_pos = first_pos[i];
        let dir = Vec3::new(disp.dx, disp.dy, disp.dz) / mag;
        // Shaft extends from atom to (displacement - cone_height)
        let shaft_len = (mag - head_h).max(0.02);
        let rot = Quat::from_rotation_arc(Vec3::Y, dir);

        // Color: green (low contribution) → red (high contribution)
        let contrib = disp.contribution.clamp(0.0, 1.0);
        let color = if pm.mode_charge_norm > 1e-8 {
            Color::srgb(0.3 + 0.7 * contrib, 0.8 * (1.0 - contrib), 0.2)
        } else {
            Color::srgb(0.8, 0.8, 0.8)
        };

        let mat = materials.add(StandardMaterial {
            base_color: color,
            emissive: LinearRgba::rgb(
                color.to_linear().red * 1.5,
                color.to_linear().green * 1.5,
                color.to_linear().blue * 0.8,
            ),
            unlit: true, ..default()
        });

        if shaft_len > 0.02 {
            let shaft = meshes.add(Cylinder::new(shaft_r, shaft_len));
            let shaft_mid = base_pos + dir * shaft_len * 0.5;
            commands.spawn((
                Mesh3d(shaft),
                MeshMaterial3d(mat.clone()),
                Transform::from_translation(shaft_mid).with_rotation(rot),
                DisplacementArrow,
            ));
        }

        // Cone head: base at end of shaft, pointing outward
        let head_base = base_pos + dir * shaft_len;
        commands.spawn((
            Mesh3d(cone.clone()),
            MeshMaterial3d(mat.clone()),
            Transform::from_translation(head_base).with_rotation(rot),
            DisplacementArrow,
        ));
    }
}

fn spawn_cell_axes(
    commands: &mut Commands,
    meshes: &mut ResMut<Assets<Mesh>>,
    materials: &mut ResMut<Assets<StandardMaterial>>,
    lattice: &LatticeData,
) {
    let shaft_r = 0.04;
    let head_r = 0.12;
    let head_h = 0.3;
    let cone = meshes.add(cone_mesh(head_r, head_h, 16));

    let colors = [
        Color::srgb(0.9, 0.2, 0.2), // X red
        Color::srgb(0.2, 0.9, 0.2), // Y green
        Color::srgb(0.2, 0.4, 1.0), // Z blue
    ];

    for axis in 0..3 {
        let dir = lattice.vecs[axis].normalize();
        let total_len = lattice.vecs[axis].length() * 1.5;
        let shaft_len = (total_len - head_h).max(0.02);
        let rot = Quat::from_rotation_arc(Vec3::Y, dir);

        let mat = materials.add(StandardMaterial {
            base_color: colors[axis],
            unlit: true,
            depth_bias: -10.0,
            ..default()
        });

        let shaft_mid = dir * shaft_len * 0.5;
        if shaft_len > 0.02 {
            let shaft = meshes.add(Cylinder::new(shaft_r, shaft_len));
            commands.spawn((
                Mesh3d(shaft),
                MeshMaterial3d(mat.clone()),
                Transform::from_translation(shaft_mid).with_rotation(rot),
                CellAxes,
                Visibility::Hidden,
            ));
        }

        let head_pos = dir * shaft_len;
        commands.spawn((
            Mesh3d(cone.clone()),
            MeshMaterial3d(mat.clone()),
            Transform::from_translation(head_pos).with_rotation(rot),
            CellAxes,
            Visibility::Hidden,
        ));
    }
}

fn spawn_bond(
    commands: &mut Commands, meshes: &mut ResMut<Assets<Mesh>>,
    material: &Handle<StandardMaterial>, a: Vec3, b: Vec3, a_idx: usize, b_idx: usize,
    vis: Visibility,
) {
    let mid = (a + b) * 0.5; let dir = (b - a).normalize_or_zero(); let len = a.distance(b);
    commands.spawn((
        Mesh3d(meshes.add(Cylinder::new(0.08, len))),
        MeshMaterial3d(material.clone()),
        Transform::from_translation(mid).with_rotation(Quat::from_rotation_arc(Vec3::Y, dir)),
        BondMarker { a: a_idx, b: b_idx, base_len: len },
        vis,
    ));
}

/// Canonical (low, high) key for an unordered parent-atom pair.
pub fn bond_pair(a: usize, b: usize) -> (usize, usize) {
    if a <= b { (a, b) } else { (b, a) }
}

/// Fractional image offsets are separated by whole lattice translations / face
/// flips; this tolerance only absorbs f32 and JSON round-trip noise.
const OFFSET_EPS: f32 = 1e-3;

fn offsets_close(a: &[f32; 3], b: &[f32; 3]) -> bool {
    (0..3).all(|k| (a[k] - b[k]).abs() < OFFSET_EPS)
}

fn vector_matches_offset(v: Vec3, o: &[f32; 3]) -> bool {
    (v.x - o[0]).abs() < OFFSET_EPS
        && (v.y - o[1]).abs() < OFFSET_EPS
        && (v.z - o[2]).abs() < OFFSET_EPS
}

/// Same parent AND the same displayed image?
pub(crate) fn bond_end_same_image(a: &BondEnd, b: &BondEnd) -> bool {
    a.parent == b.parent && offsets_close(&a.offset, &b.offset)
}

/// Find a hand-made bond whose two endpoints are EXACTLY the clicked images
/// (either stored orientation). Legacy entries (no offsets) never match here.
fn find_manual_bond_exact(data: &CrystalData, ea: &BondEnd, eb: &BondEnd) -> Option<usize> {
    for (i, p) in data.manual_bonds.iter().enumerate() {
        let offs: &[[f32; 3]; 2] = match data.manual_bond_offsets.get(i) {
            Some(Some(o)) => o,
            _ => continue,
        };
        let (oa, ob) = (&offs[0], &offs[1]);
        let direct = ea.parent == p[0] && eb.parent == p[1]
            && offsets_close(&ea.offset, oa) && offsets_close(&eb.offset, ob);
        let swapped = ea.parent == p[1] && eb.parent == p[0]
            && offsets_close(&ea.offset, ob) && offsets_close(&eb.offset, oa);
        if direct || swapped { return Some(i); }
    }
    None
}

/// Find a legacy parent-level hand-made bond (no image offsets) for the same
/// parent pair.
fn find_legacy_manual_bond(data: &CrystalData, ea: &BondEnd, eb: &BondEnd) -> Option<usize> {
    let k = bond_pair(ea.parent, eb.parent);
    for (i, p) in data.manual_bonds.iter().enumerate() {
        if bond_pair(p[0], p[1]) != k { continue; }
        let has_offsets = match data.manual_bond_offsets.get(i) {
            Some(Some(_)) => true,
            _ => false,
        };
        if !has_offsets { return Some(i); }
    }
    None
}

/// Drop every hand-made/suppressed pair (the UI "clear" button) and reset the
/// transient endpoint state.
pub(crate) fn clear_bond_overrides(data: &mut CrystalData, bond_edit: &mut BondEdit) {
    let n = data.manual_bonds.len() + data.removed_bonds.len();
    data.manual_bonds.clear();
    data.manual_bond_offsets.clear();
    data.removed_bonds.clear();
    bond_edit.first = None;
    bond_edit.pending = None;
    bond_edit.status = format!("cleared {} hand-made bond pair(s)", n);
}

/// Hand-made bonds are indexed by PARENT atom index. A slab / vacuum /
/// supercell apply rewrites the atom list, so old indices would silently point
/// at different atoms — the builder returns a structure with empty override
/// lists. Count what the current structure is about to lose, clear the
/// transient click state, and report it. The snapshot keeps the pre-apply
/// structure (including its overrides), so Reset restores them.
pub(crate) fn note_bond_overrides_dropped(old: &CrystalData, bond_edit: &mut BondEdit) {
    let n = old.manual_bonds.len() + old.removed_bonds.len();
    bond_edit.first = None;
    bond_edit.pending = None;
    if n > 0 {
        bond_edit.status = format!(
            "hand-made bonds dropped ({n} pair(s); atom list changed — Reset restores them)");
    }
}

/// Decide which image pairs get a bond cylinder. Pure function of the
/// structure + display positions, so the rule is unit-testable without a Bevy
/// world.
///
/// Only hand-made bonds (`manual_bonds`) are drawn at present: the automatic
/// generator is disabled (the B key is reserved for a future neural-potential
/// bond predictor, which will add its pairs here and still respect
/// `removed_bonds`).
///
/// * An image-resolved entry (`manual_bond_offsets[i] == Some(...)`) is drawn
///   between EXACTLY the displayed images the user clicked: the endpoint is
///   located by parent atom + fractional image offset. The bond therefore sits
///   between the two clicked spheres even when other images of the same parents
///   are equally close.
/// * A legacy entry (`None` / missing) keeps the old fallback: the closest
///   displayed image pair of the two parents. Because that search only sees the
///   CURRENTLY DISPLAYED images, it may pick a farther image in slab/vacuum
///   structures (legacy limitation only).
///
/// Output is deduplicated by displayed-image pair; same-parent pairs are valid
/// when they refer to two different images.
pub(crate) fn bond_pairs(
    data: &CrystalData, positions: &[Vec3], parent_indices: &[usize],
    image_offsets: &[Vec3],
) -> Vec<(usize, usize)> {
    let mut out: Vec<(usize, usize)> = Vec::new();
    if data.manual_bonds.is_empty() { return out; }

    // parent atom -> image indices, so each forced pair costs |images|² not n²
    let mut images_of: std::collections::HashMap<usize, Vec<usize>> = std::collections::HashMap::new();
    for (i, &p) in parent_indices.iter().enumerate() {
        if i >= positions.len() { break; }
        images_of.entry(p).or_default().push(i);
    }
    let mut seen: std::collections::HashSet<(usize, usize)> = std::collections::HashSet::new();
    let find_image = |images: &[usize], off: &[f32; 3]| -> Option<usize> {
        images.iter().copied().find(|&i| {
            i < image_offsets.len() && vector_matches_offset(image_offsets[i], off)
        })
    };
    for (bi, p) in data.manual_bonds.iter().enumerate() {
        let (a, b) = (p[0], p[1]);
        if a >= data.atoms.len() || b >= data.atoms.len() { continue; }
        let (Some(ia), Some(ib)) = (images_of.get(&a), images_of.get(&b)) else { continue };

        let explicit = match data.manual_bond_offsets.get(bi) {
            Some(Some(o)) => Some(o),
            _ => None,
        };
        if let Some([oa, ob]) = explicit {
            if offsets_close(oa, ob) { continue; }   // both ends are the same image
            let (Some(i), Some(j)) = (find_image(ia, oa), find_image(ib, ob)) else { continue };
            if i == j { continue; }
            let key = bond_pair(i, j);
            if seen.insert(key) { out.push((i, j)); }
        } else {
            if a == b { continue; }   // legacy entry cannot identify two images
            let mut best: Option<(f32, usize, usize)> = None;
            for &i in ia {
                for &j in ib {
                    if i == j { continue; }
                    let d = positions[i].distance(positions[j]);
                    if best.map_or(true, |(bd, _, _)| d < bd) { best = Some((d, i, j)); }
                }
            }
            if let Some((_, i, j)) = best {
                let key = bond_pair(i, j);
                if seen.insert(key) { out.push((i, j)); }
            }
        }
    }
    out
}

fn spawn_structure_bonds(
    commands: &mut Commands, meshes: &mut ResMut<Assets<Mesh>>,
    bond_mat: &Handle<StandardMaterial>,
    data: &CrystalData, positions: &[Vec3], parent_indices: &[usize],
    image_offsets: &[Vec3],
    vis: Visibility,
) {
    for (i, j) in bond_pairs(data, positions, parent_indices, image_offsets) {
        spawn_bond(commands, meshes, bond_mat, positions[i], positions[j], i, j, vis);
    }
}

fn display_mode_system(
    keys: Res<ButtonInput<KeyCode>>,
    mut display: ResMut<DisplayMode>,
    mut atoms: Query<&mut Transform, (With<AtomMarker>, Without<BondMarker>)>,
    picking: Res<PickingState>,
    atom_info: Res<ui::AtomInfo>,
    bonds: Query<Entity, With<BondMarker>>,
    cells: Query<Entity, With<CellMarker>>,
    mut commands: Commands,
    mut contexts: EguiContexts,
    mut bond_edit: ResMut<BondEdit>,
) {
    if contexts.try_ctx_mut().is_some_and(|c| c.wants_keyboard_input()) { return; }
    // L cycles the bond-edit mode: off → add → remove → off. (Not N — that is
    // the "move atom down" key of the HKUMIN movement set.)
    if keys.just_pressed(KeyCode::KeyL) {
        bond_edit.mode = match bond_edit.mode { 0 => 1, 1 => 2, _ => 0 };
        bond_edit.first = None;
        bond_edit.pending = None;
        bond_edit.status = match bond_edit.mode {
            1 => "bond edit: click two atoms to BOND them".to_string(),
            2 => "bond edit: click two atoms to UNBOND them".to_string(),
            _ => "bond edit off".to_string(),
        };
    }
    let update_scales = |mode: &mut u8| -> bool {
        let changed = matches!(
            (keys.just_pressed(KeyCode::Digit1), keys.just_pressed(KeyCode::Digit2), keys.just_pressed(KeyCode::Digit3)),
            (true, _, _) | (_, true, _) | (_, _, true)
        );
        if !changed { return false; }
        if keys.just_pressed(KeyCode::Digit1) { *mode = 1; }
        if keys.just_pressed(KeyCode::Digit2) { *mode = 2; }
        if keys.just_pressed(KeyCode::Digit3) { *mode = 3; }
        true
    };

    if update_scales(&mut display.mode) {
        // Collect parent atom scales
        let n = atom_info.elements.len();
        let mut scales: Vec<f32> = vec![1.0; n];
        for i in 0..n {
            scales[i] = match display.mode {
                1 => 1.0,   // ball-stick: uniform viewing size
                2 => resources::ionic_radius(&atom_info.elements[i]) / 0.5,
                3 => resources::atomic_radius(&atom_info.elements[i]) / 0.5,
                _ => 1.0,
            };
        }
        for (i, mut t) in atoms.iter_mut().enumerate() {
            if i < picking.parent_indices.len() {
                let p = picking.parent_indices[i];
                if p < scales.len() {
                    t.scale = Vec3::splat(scales[p]);
                }
            }
        }
        // Show/hide bonds per mode
        display.show_bonds = display.mode != 2;
        let vis = if display.show_bonds { Visibility::Visible } else { Visibility::Hidden };
        for e in bonds.iter() { commands.entity(e).insert(vis); }
    }
    if keys.just_pressed(KeyCode::KeyC) {
        display.show_cell = !display.show_cell;
        let vis = if display.show_cell { Visibility::Visible } else { Visibility::Hidden };
        for e in cells.iter() { commands.entity(e).insert(vis); }
    }
    if keys.just_pressed(KeyCode::KeyA) {
        display.show_axes = !display.show_axes;
    }
    // Note: hiding/showing atoms is done via the "Hide Atoms"/"Show Atoms"
    // button in the left panel (not a keyboard key), so no key toggle here.
}

/// Apply the hide/show-atoms flag to every atom entity (change-detected so
/// the per-frame cost is zero while the flag is static).
fn apply_atom_visibility(
    display: Res<DisplayMode>,
    mut prev: Local<bool>,
    atoms: Query<Entity, With<AtomMarker>>,
    mut commands: Commands,
) {
    let new = display.show_atoms;
    if *prev != new {
        *prev = new;
        let vis = if new { Visibility::Visible } else { Visibility::Hidden };
        for e in atoms.iter() { commands.entity(e).insert(vis); }
    }
}

fn default_cu_fcc() -> CrystalData {
    crystal::CrystalData {
        lattice: crystal::Lattice { a: 3.615, b: 3.615, c: 3.615, alpha: 90.0, beta: 90.0, gamma: 90.0 },
        atoms: vec![
            crystal::AtomData { element: "Cu".into(), x: 0.0, y: 0.0, z: 0.0, label: "1".into() },
            crystal::AtomData { element: "Cu".into(), x: 1.8075, y: 1.8075, z: 0.0, label: "2".into() },
            crystal::AtomData { element: "Cu".into(), x: 1.8075, y: 0.0, z: 1.8075, label: "3".into() },
            crystal::AtomData { element: "Cu".into(), x: 0.0, y: 1.8075, z: 1.8075, label: "4".into() },
        ],
        positions_fractional: false,
        modified: false,
        phonon_modes: None,
        slab: None,
        vacuum: None,
        supercell: None,
        manual_bonds: Vec::new(),
        manual_bond_offsets: Vec::new(),
        removed_bonds: Vec::new(),
    }
}

/// Convert CubeData atoms (excluding mobile atom) to CrystalData for 2D PES rendering.
fn crystal_data_from_pes_cube(cube: &CubeData, mobile_idx: usize) -> CrystalData {
    let lattice = cube.to_lattice();
    let inv = lattice.inverse_vectors();
    crystal::CrystalData {
        lattice,
        atoms: cube.atoms.iter().enumerate()
            .filter(|(i, _)| *i != mobile_idx)
            .map(|(_, a)| {
                let cart_x = a.x as f32; let cart_y = a.y as f32; let cart_z = a.z_coord as f32;
                let fx = inv[0][0]*cart_x + inv[0][1]*cart_y + inv[0][2]*cart_z;
                let fy = inv[1][0]*cart_x + inv[1][1]*cart_y + inv[1][2]*cart_z;
                let fz = inv[2][0]*cart_x + inv[2][1]*cart_y + inv[2][2]*cart_z;
                crystal::AtomData {
                    element: atom_z_to_symbol(a.z),
                    x: fx, y: fy, z: fz,
                    label: String::new(),
                }
            }).collect(),
        positions_fractional: true,
        modified: false,
        phonon_modes: None,
        slab: None,
        vacuum: None,
        supercell: None,
        manual_bonds: Vec::new(),
        manual_bond_offsets: Vec::new(),
        removed_bonds: Vec::new(),
    }
}

/// Convert CubeData atoms to CrystalData for shared rendering.
fn crystal_data_from_cube(cube: &CubeData) -> CrystalData {
    let lattice = cube.to_lattice();
    crystal::CrystalData {
        lattice,
        atoms: cube.atoms.iter().map(|a| crystal::AtomData {
            element: atom_z_to_symbol(a.z),
            x: a.x, y: a.y, z: a.z_coord,
            label: String::new(),
        }).collect(),
        positions_fractional: false,
        modified: false,
        phonon_modes: None,
        slab: None,
        vacuum: None,
        supercell: None,
        manual_bonds: Vec::new(),
        manual_bond_offsets: Vec::new(),
        removed_bonds: Vec::new(),
    }
}

/// Atomic number → element symbol (supports up to Xe, 54).
pub(crate) fn atom_z_to_symbol(z: i32) -> String {
    const SYM: &[&str] = &[
        "X", "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne",
        "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca",
        "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
        "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr",
        "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn",
        "Sb", "Te", "I", "Xe",
    ];
    if z >= 0 && (z as usize) < SYM.len() { SYM[z as usize].to_string() } else { format!("Z{}", z) }
}

/// Toggle surface visibility with S key (handles both 2D and 3D PES).
fn toggle_surface_combined(
    keys: Res<ButtonInput<KeyCode>>,
    mut pes_state: Option<ResMut<PesState>>,
    mut pes3d_state: Option<ResMut<Pes3dState>>,
    mut vis_q: ParamSet<(
        Query<&mut Visibility, With<PesSurface>>,
        Query<&mut Visibility, With<IsoSurface>>,
        Query<&mut Visibility, With<SlicePlaneMesh>>,
        Query<&mut Visibility, With<VolumeProxy>>,
        Query<&mut Visibility, With<SphereSurface>>,
    )>,
    mut contexts: EguiContexts,
) {
    if contexts.try_ctx_mut().is_some_and(|c| c.wants_keyboard_input()) { return; }
    if !keys.just_pressed(KeyCode::KeyS) { return; }
    // 3D takes priority
    if let Some(ref mut ps) = pes3d_state {
        ps.show_surface = !ps.show_surface;
        let vis = if ps.show_surface { Visibility::Inherited } else { Visibility::Hidden };
        if ps.vis_mode == VisMode::Isosurface {
            for mut v in vis_q.p1().iter_mut() { *v = vis; }
        } else if ps.vis_mode == VisMode::Volume {
            for mut v in vis_q.p3().iter_mut() { *v = vis; }
        } else if ps.vis_mode == VisMode::Slice {
            for mut v in vis_q.p2().iter_mut() { *v = vis; }
        } else if matches!(ps.vis_mode, VisMode::Sphere | VisMode::Migration | VisMode::MigrationRaw) {
            for mut v in vis_q.p4().iter_mut() { *v = vis; }
        }
        return;
    }
    if let Some(ref mut ps) = pes_state {
        ps.show_surface = !ps.show_surface;
        let vis = if ps.show_surface { Visibility::Inherited } else { Visibility::Hidden };
        for mut v in vis_q.p0().iter_mut() { *v = vis; }
    }
}

/// Adjust color clip range with -/+ keys for 2D PES.
/// Integer step counter (0..14) → symmetric exponential scale via 0.8^step.
/// just_pressed → instant response; held → throttle-repeat at ~6.7 Hz.
fn update_color_clip(
    keys: Res<ButtonInput<KeyCode>>,
    time: Res<Time>,
    mut pes_state: Option<ResMut<PesState>>,
    mut contexts: EguiContexts,
    mut repeat_timer: Local<f32>,
) {
    if contexts.try_ctx_mut().is_some_and(|c| c.wants_keyboard_input()) { return; }
    let ps = match pes_state.as_mut() { Some(ps) => ps, None => return };

    if keys.just_pressed(KeyCode::KeyR) {
        ps.color_step = 0;
        *repeat_timer = 0.0;
        return;
    }

    let just_plus  = keys.just_pressed(KeyCode::Equal) || keys.just_pressed(KeyCode::NumpadAdd);
    let just_minus = keys.just_pressed(KeyCode::Minus) || keys.just_pressed(KeyCode::NumpadSubtract);
    let held_plus  = keys.pressed(KeyCode::Equal) || keys.pressed(KeyCode::NumpadAdd);
    let held_minus = keys.pressed(KeyCode::Minus) || keys.pressed(KeyCode::NumpadSubtract);

    let active = if just_plus || just_minus {
        *repeat_timer = 0.0;
        true
    } else if held_plus || held_minus {
        *repeat_timer += time.delta_secs();
        if *repeat_timer >= 0.15 {
            *repeat_timer = 0.0;
            true
        } else {
            false
        }
    } else {
        *repeat_timer = 0.0;
        false
    };

    if !active { return; }

    let new_step = if just_plus || held_plus {
        (ps.color_step + 1).min(COLOR_STEP_MAX)
    } else {
        (ps.color_step - 1).max(COLOR_STEP_MIN)
    };
    if new_step != ps.color_step {
        ps.color_step = new_step;
    }
}

/// Stored 2D PES data for mesh rebuild on color_clip change.
#[derive(Resource)]
struct PesDataResource(pes::PesData);

/// Rebuild 2D PES surface mesh when color_clip changes.
fn update_pes_surface(
    pes_state: Option<Res<PesState>>,
    pes_data: Option<Res<PesDataResource>>,
    mut commands: Commands,
    mut meshes: ResMut<Assets<Mesh>>,
    mut images: ResMut<Assets<Image>>,
    mut materials: ResMut<Assets<StandardMaterial>>,
    surface_q: Query<Entity, With<PesSurface>>,
) {
    let ps = match pes_state.as_ref() { Some(ps) => ps, None => return };
    if !ps.is_changed() { return; }
    let pd = match pes_data.as_ref() { Some(pd) => pd, None => return };

    for e in surface_q.iter() { commands.entity(e).despawn(); }

    if let Some((mesh, tex)) = pd.0.generate_surface(step_to_clip(ps.color_step)) {
        let mat = materials.add(StandardMaterial {
            base_color_texture: Some(images.add(tex)),
            alpha_mode: AlphaMode::Blend, unlit: true, ..default()
        });
        let vis = if ps.show_surface { Visibility::Inherited } else { Visibility::Hidden };
        commands.spawn((Mesh3d(meshes.add(mesh)), MeshMaterial3d(mat), PesSurface, vis));
    }
}

/// Switch 3D PES visualization mode (4=isosurface, 5=volume, 6=slice,
/// 7=fixed-radius sphere, 8=radial-stationary migration surface,
/// 9=raw migration surface (unfilled, for Euler-characteristic measurement)).
fn toggle_pes3d_mode(
    keys: Res<ButtonInput<KeyCode>>,
    mut pes3d_state: Option<ResMut<Pes3dState>>,
    mut vis_q: ParamSet<(
        Query<&mut Visibility, With<IsoSurface>>,
        Query<&mut Visibility, With<VolumeProxy>>,
        Query<&mut Visibility, With<SlicePlaneMesh>>,
        Query<&mut Visibility, With<SphereSurface>>,
    )>,
    mut contexts: EguiContexts,
) {
    if contexts.try_ctx_mut().is_some_and(|c| c.wants_keyboard_input()) { return; }
    let ps = match pes3d_state.as_mut() { Some(ps) => ps, None => return };

    let new_mode = if keys.just_pressed(KeyCode::Digit4) {
        Some(VisMode::Isosurface)
    } else if keys.just_pressed(KeyCode::Digit5) {
        Some(VisMode::Volume)
    } else if keys.just_pressed(KeyCode::Digit6) {
        Some(VisMode::Slice)
    } else if keys.just_pressed(KeyCode::Digit7) {
        Some(VisMode::Sphere)
    } else if keys.just_pressed(KeyCode::Digit8) {
        Some(VisMode::Migration)
    } else if keys.just_pressed(KeyCode::Digit9) {
        Some(VisMode::MigrationRaw)
    } else { None };

    if let Some(mode) = new_mode {
        ps.vis_mode = mode;
        let show = ps.show_surface;
        let vis_on = if show { Visibility::Inherited } else { Visibility::Hidden };
        for mut v in vis_q.p0().iter_mut() { *v = if ps.vis_mode == VisMode::Isosurface { vis_on } else { Visibility::Hidden }; }
        for mut v in vis_q.p1().iter_mut() { *v = if ps.vis_mode == VisMode::Volume { vis_on } else { Visibility::Hidden }; }
        for mut v in vis_q.p2().iter_mut() { *v = if ps.vis_mode == VisMode::Slice { vis_on } else { Visibility::Hidden }; }
        for mut v in vis_q.p3().iter_mut() {
            *v = if matches!(ps.vis_mode, VisMode::Sphere | VisMode::Migration | VisMode::MigrationRaw) { vis_on } else { Visibility::Hidden };
        }
    }
}

/// Adjust isosurface isovalue with -/+ keys.
/// Tap → single step; hold → continuous after 400ms initial delay, then 80ms repeat.
fn update_isosurface(
    keys: Res<ButtonInput<KeyCode>>,
    time: Res<Time>,
    mut pes3d_state: Option<ResMut<Pes3dState>>,
    mut contexts: EguiContexts,
    mut hold_time: Local<f32>,
) {
    if contexts.try_ctx_mut().is_some_and(|c| c.wants_keyboard_input()) { return; }
    let ps = match pes3d_state.as_mut() { Some(ps) => ps, None => return };
    // +/- adjusts iso_value (Isosurface mode) or vol_iso_ref (Volume mode —
    // the energy-layer window center). update_isosurface_mesh has its own
    // Isosurface guard so the MC mesh is not rebuilt in Volume mode.
    if ps.vis_mode == VisMode::Slice { return; }

    let just_plus  = keys.just_pressed(KeyCode::Equal) || keys.just_pressed(KeyCode::NumpadAdd);
    let just_minus = keys.just_pressed(KeyCode::Minus) || keys.just_pressed(KeyCode::NumpadSubtract);
    let held_plus  = keys.pressed(KeyCode::Equal) || keys.pressed(KeyCode::NumpadAdd);
    let held_minus = keys.pressed(KeyCode::Minus) || keys.pressed(KeyCode::NumpadSubtract);

    let delta = ps.iso_step;

    // Instant single-step on tap
    if just_plus {
        if ps.vis_mode == VisMode::Volume {
            ps.vol_iso_ref = (ps.vol_iso_ref + delta).min(ps.e_max);
        } else {
            ps.iso_value = (ps.iso_value + delta).min(ps.e_max);
        }
        *hold_time = 0.0;
        return;
    }
    if just_minus {
        if ps.vis_mode == VisMode::Volume {
            ps.vol_iso_ref = (ps.vol_iso_ref - delta).max(ps.e_min);
        } else {
            ps.iso_value = (ps.iso_value - delta).max(ps.e_min);
        }
        *hold_time = 0.0;
        return;
    }

    // Continuous repeat on hold (400ms initial delay, then every 80ms)
    if !held_plus && !held_minus { *hold_time = 0.0; return; }

    *hold_time += time.delta_secs();
    let initial_delay = 0.4;  // wait 400ms before first auto-repeat
    let repeat_interval = 0.08;  // then every 80ms

    if *hold_time < initial_delay { return; }
    let elapsed = *hold_time - initial_delay;
    let steps = (elapsed / repeat_interval).floor() as i32;
    if steps < 1 { return; }
    *hold_time = initial_delay + elapsed - steps as f32 * repeat_interval;

    let step_delta = delta * steps as f32;
    if held_plus {
        if ps.vis_mode == VisMode::Volume {
            ps.vol_iso_ref = (ps.vol_iso_ref + step_delta).min(ps.e_max);
        } else {
            ps.iso_value = (ps.iso_value + step_delta).min(ps.e_max);
        }
    } else {
        if ps.vis_mode == VisMode::Volume {
            ps.vol_iso_ref = (ps.vol_iso_ref - step_delta).max(ps.e_min);
        } else {
            ps.iso_value = (ps.iso_value - step_delta).max(ps.e_min);
        }
    }
}

/// Parameters of the last-built isosurface — the mesh is rebuilt ONLY when
/// these actually change. (is_changed() cannot be used: egui constructs its
/// DragValue/Slider widgets with &mut references every frame, which marks
/// Pes3dState as changed every frame via DerefMut → per-frame despawn/respawn
/// → visible flickering.)
#[derive(Default, Clone, Copy, PartialEq)]
struct IsoBuildCache {
    iso_value: f32,
    color_min: f32,
    color_max: f32,
    clip_x: [f32; 2],
    clip_y: [f32; 2],
    clip_z: [f32; 2],
    iso_material: IsoMaterial,  // material preset (alpha is baked into the mesh material)
}

/// Rebuild isosurface mesh when isovalue/color/clip actually change.
fn update_isosurface_mesh(
    pes3d_state: Option<Res<Pes3dState>>,
    cube: Option<Res<CubeResource>>,
    mut commands: Commands,
    mut meshes: ResMut<Assets<Mesh>>,
    mut images: ResMut<Assets<Image>>,
    mut materials: ResMut<Assets<StandardMaterial>>,
    iso_q: Query<Entity, With<IsoSurface>>,
    mut cache: Local<IsoBuildCache>,
) {
    let ps = match pes3d_state.as_ref() { Some(ps) => ps, None => return };
    if ps.vis_mode != VisMode::Isosurface { return; }

    let cur = IsoBuildCache {
        iso_value: ps.iso_value,
        color_min: ps.color_min,
        color_max: ps.color_max,
        clip_x: ps.clip_x,
        clip_y: ps.clip_y,
        clip_z: ps.clip_z,
        iso_material: ps.iso_material,
    };
    if *cache == cur { return; }  // nothing actually changed — keep the mesh
    *cache = cur;

    let cube = match cube.as_ref() { Some(c) => c, None => return };
    let lattice = cube.0.to_lattice();
    let frac_range = cube.0.pes_meta.as_ref()
        .and_then(|m| {
            let fx = m.fx_range.unwrap_or([0.0, 1.0]);
            let fy = m.fy_range.unwrap_or([0.0, 1.0]);
            let fz = m.fz_range.unwrap_or([0.0, 1.0]);
            Some([fx, fy, fz])
        })
        .unwrap_or([[0.0, 1.0], [0.0, 1.0], [0.0, 1.0]]);

    // Despawn old isosurface
    for e in iso_q.iter() { commands.entity(e).despawn(); }

    // Build new mesh
    if let Some(mc_mesh) = marching_cubes_mesh(
        &cube.0.field, cube.0.nx, cube.0.ny, cube.0.nz,
        &frac_range, &lattice,
        ps.iso_value, ps.color_min, ps.color_max,
        ps.clip_x, ps.clip_y, ps.clip_z,
    ) {
        let colormap = PesData::generate_surface_static(ps.color_min, ps.color_max);
        let alpha = ps.iso_material.alpha();
        let tex = materials.add(StandardMaterial {
            base_color_texture: Some(images.add(colormap)),
            base_color: Color::srgba(1.0, 1.0, 1.0, alpha),  // apply alpha from material preset
            alpha_mode: if alpha < 1.0 { AlphaMode::Blend } else { AlphaMode::Opaque },
            unlit: true,
            cull_mode: None,
            ..default()
        });
        let vis = if ps.show_surface { Visibility::Inherited } else { Visibility::Hidden };
        commands.spawn((Mesh3d(meshes.add(mc_mesh)), MeshMaterial3d(tex), IsoSurface, vis));
    }
}

/// Parameters of the last-built shared 7/8 surface mesh (SphereSurface
/// entity) — rebuilt only when these actually change (same flicker rationale
/// as IsoBuildCache). `built_mode` records which mode the current mesh was
/// built for: without it, switching 8→7 sees identical sphere params and
/// skips the rebuild, leaving the migration mesh on screen (and vice versa).
#[derive(Default, Clone, PartialEq)]
struct SurfaceBuildCache {
    built_mode: Option<VisMode>,
    center_frac: [f32; 3],
    radius: f32,
    e_cap: f32,
    show_shell: bool,
    centers: Vec<[f32; 3]>,
    color_min: f32,
    color_max: f32,
    material: IsoMaterial,
}

/// Rebuild the shared mode-7 (sphere) / mode-8 (migration) / mode-9
/// (raw migration: ①/② filled, ③ kept red) surface mesh when
/// its parameters — or the active mode — actually change. Modes 4/5/6 use
/// their own entities and are toggled by visibility only.
fn update_surface_mesh(
    pes3d_state: Option<ResMut<Pes3dState>>,
    cube: Option<Res<CubeResource>>,
    mut commands: Commands,
    mut meshes: ResMut<Assets<Mesh>>,
    mut materials: ResMut<Assets<StandardMaterial>>,
    surf_q: Query<Entity, With<SphereSurface>>,
    mut cache: Local<SurfaceBuildCache>,
) {
    let mut ps = match pes3d_state { Some(ps) => ps, None => return };
    let cube = match cube.as_ref() { Some(c) => c, None => return };
    let lattice = cube.0.to_lattice();

    let centers: Vec<Vec3> = if matches!(ps.vis_mode, VisMode::Migration | VisMode::MigrationRaw) {
        sphere_section::detect_cage_centers(&cube.0)
    } else { Vec::new() };

    let cur = match ps.vis_mode {
        VisMode::Sphere => {
            // Resolve the sphere center to fractional coordinates
            let center_frac = if ps.sphere_center_idx == usize::MAX {
                Vec3::from_array(ps.sphere_center_custom)
            } else {
                let i = ps.sphere_center_idx.min(cube.0.atoms.len().saturating_sub(1));
                let a = &cube.0.atoms[i];
                let inv = lattice.inverse_vectors();
                Lattice::apply_inverse(&inv, Vec3::new(a.x, a.y, a.z_coord))
            };
            SurfaceBuildCache {
                built_mode: Some(VisMode::Sphere),
                center_frac: center_frac.to_array(),
                radius: ps.sphere_radius,
                e_cap: 0.0, show_shell: false,
                centers: Vec::new(),
                color_min: ps.color_min, color_max: ps.color_max,
                material: ps.iso_material,
            }
        }
        VisMode::Migration => SurfaceBuildCache {
            built_mode: Some(VisMode::Migration),
            center_frac: [0.0; 3],
            radius: 0.0,
            e_cap: ps.mig_e_cap,
            show_shell: ps.mig_show_shell,
            centers: centers.iter().map(|c| c.to_array()).collect(),
            color_min: ps.color_min, color_max: ps.color_max,
            material: ps.iso_material,
        },
        VisMode::MigrationRaw => SurfaceBuildCache {
            // Same parameter space as Migration (mode 8), but built_mode is
            // MigrationRaw so a 8↔9 switch forces a rebuild (the fill
            // policy + opt gating differ even with identical parameters).
            built_mode: Some(VisMode::MigrationRaw),
            center_frac: [0.0; 3],
            radius: 0.0,
            e_cap: ps.mig_e_cap,
            show_shell: ps.mig_show_shell,
            centers: centers.iter().map(|c| c.to_array()).collect(),
            color_min: ps.color_min, color_max: ps.color_max,
            material: ps.iso_material,
        },
        _ => return,   // modes 4/5/6 have their own entities
    };

    if *cache == cur { return; }  // nothing actually changed — keep the mesh

    for e in surf_q.iter() { commands.entity(e).despawn(); }

    // Clear any stale raw-topology readout before rebuilding the mesh: only
    // the raw (mode 9) arm re-populates it.
    ps.raw_topo = None;
    let mesh = match ps.vis_mode {
        VisMode::Sphere => sphere_section::sphere_section_mesh(
            &cube.0.field, cube.0.nx, &lattice,
            Vec3::from_array(cur.center_frac), ps.sphere_radius,
            ps.color_min, ps.color_max, ps.iso_material),
        VisMode::Migration => match sphere_section::migration_surface_mesh(
            &cube.0.field, cube.0.nx, &lattice,
            &centers, ps.mig_e_cap, ps.mig_show_shell,
            ps.color_min, ps.color_max, ps.iso_material) {
            Some(m) => m, None => return,
        },
        VisMode::MigrationRaw => match sphere_section::migration_surface_mesh_raw(
            &cube.0.field, cube.0.nx, &lattice,
            &centers, ps.mig_e_cap, ps.mig_show_shell,
            ps.color_min, ps.color_max, ps.iso_material) {
            Some((m, topo)) => {
                ps.raw_topo = Some(topo);
                m
            }
            None => return,
        },
        _ => return,
    };
    let alpha = ps.iso_material.alpha();
    let mat = materials.add(StandardMaterial {
        base_color: Color::WHITE,   // per-vertex colors replace base_color
        alpha_mode: if alpha < 1.0 { AlphaMode::Blend } else { AlphaMode::Opaque },
        unlit: true,
        cull_mode: None,
        ..default()
    });
    let vis = if ps.show_surface { Visibility::Inherited } else { Visibility::Hidden };
    commands.spawn((Mesh3d(meshes.add(mesh)), MeshMaterial3d(mat), SphereSurface, vis));
    *cache = cur;   // only after a successful build — a failed build retries
}

/// Write positions + per-vertex RGBA colors + triangle indices as an ASCII
/// PLY (Blender imports the vertex colors as a "Col" attribute). Called
/// directly from the mode-8 / mode-9 "Export PLY" button / E key.
pub(crate) fn write_mesh_ply(mesh: &Mesh, path: &str) -> Result<(usize, usize), String> {
    use std::io::Write;
    let positions = match mesh.attribute(Mesh::ATTRIBUTE_POSITION) {
        Some(bevy::render::mesh::VertexAttributeValues::Float32x3(v)) => v,
        _ => return Err("no Float32x3 positions".into()),
    };
    let colors = match mesh.attribute(Mesh::ATTRIBUTE_COLOR) {
        Some(bevy::render::mesh::VertexAttributeValues::Float32x4(v)) => v,
        _ => return Err("no Float32x4 vertex colors".into()),
    };
    let indices = match mesh.indices() {
        Some(bevy::render::mesh::Indices::U32(v)) => v,
        _ => return Err("no U32 indices".into()),
    };
    let f = std::fs::File::create(path).map_err(|e| e.to_string())?;
    let mut w = std::io::BufWriter::new(f);
    writeln!(w, "ply").unwrap();
    writeln!(w, "format ascii 1.0").unwrap();
    writeln!(w, "element vertex {}", positions.len()).unwrap();
    writeln!(w, "property float x").unwrap();
    writeln!(w, "property float y").unwrap();
    writeln!(w, "property float z").unwrap();
    writeln!(w, "property uchar red").unwrap();
    writeln!(w, "property uchar green").unwrap();
    writeln!(w, "property uchar blue").unwrap();
    writeln!(w, "element face {}", indices.len() / 3).unwrap();
    writeln!(w, "property list uchar int vertex_indices").unwrap();
    writeln!(w, "end_header").unwrap();
    for (i, p) in positions.iter().enumerate() {
        let c = colors[i];
        let (r, g, b) = (
            (c[0] * 255.0).round().clamp(0.0, 255.0) as u8,
            (c[1] * 255.0).round().clamp(0.0, 255.0) as u8,
            (c[2] * 255.0).round().clamp(0.0, 255.0) as u8,
        );
        writeln!(w, "{} {} {} {} {} {}", p[0], p[1], p[2], r, g, b).unwrap();
    }
    for tri in indices.chunks(3) {
        writeln!(w, "3 {} {} {}", tri[0], tri[1], tri[2]).unwrap();
    }
    w.flush().map_err(|e| e.to_string())?;
    Ok((positions.len(), indices.len() / 3))
}

/// Parameters of the last-built slice planes — rebuild only when these
/// actually change (same flicker rationale as IsoBuildCache).
#[derive(Default, Clone, Copy, PartialEq)]
struct SliceBuildCache {
    slice_axis: u8,
    slice_pos: f32,
    color_min: f32,
    color_max: f32,
    color_clip: f32,
}

/// Update slice plane textures when axis/position/color_clip changes.
fn update_slices_inner(
    pes3d_state: Option<Res<Pes3dState>>,
    cube: Option<Res<CubeResource>>,
    mut meshes: ResMut<Assets<Mesh>>,
    mut images: ResMut<Assets<Image>>,
    mut materials: ResMut<Assets<StandardMaterial>>,
    slice_q: Query<Entity, With<SlicePlaneMesh>>,
    mut commands: Commands,
    mut cache: Local<SliceBuildCache>,
) {
    let ps = match pes3d_state.as_ref() { Some(ps) => ps, None => return };
    let cur = SliceBuildCache {
        slice_axis: ps.slice_axis,
        slice_pos: ps.slice_pos,
        color_min: ps.color_min,
        color_max: ps.color_max,
        color_clip: ps.color_clip,
    };
    if *cache == cur { return; }  // nothing actually changed — keep planes
    *cache = cur;
    let cube = match cube.as_ref() { Some(c) => c, None => return };

    // Regenerate all slice textures (despawn old, spawn new)
    for entity in slice_q.iter() { commands.entity(entity).despawn(); }
    let lattice = cube.0.to_lattice();
    for axis in 0u8..3 {
        let pos = if axis == ps.slice_axis { ps.slice_pos } else { 0.5 };
        let sm = meshes.add(slice_plane_mesh(&lattice, axis, pos));
        let tex = generate_slice_texture(
            &cube.0.field, cube.0.nx, cube.0.ny, cube.0.nz,
            axis, pos, ps.color_min, ps.color_max, ps.color_clip,
        );
        let mat = materials.add(StandardMaterial {
            base_color_texture: Some(images.add(tex)),
            alpha_mode: AlphaMode::Blend, unlit: true, ..default()
        });
        let vis = if ps.show_surface && ps.vis_mode == VisMode::Slice { Visibility::Inherited } else { Visibility::Hidden };
        commands.spawn((Mesh3d(sm), MeshMaterial3d(mat), SlicePlaneMesh, vis));
    }
}

/// Toggle arrow visibility based on PhononState
fn sync_arrow_visibility(
    phonon_state: Option<Res<PhononState>>,
    mut arrow_q: Query<&mut Visibility, With<DisplacementArrow>>,
) {
    let Some(state) = phonon_state else { return };
    if !state.is_changed() { return; }
    let vis = if state.show_arrows { Visibility::Inherited } else { Visibility::Hidden };
    for mut v in arrow_q.iter_mut() {
        *v = vis;
    }
}

/// Toggle cell axes visibility based on DisplayMode.show_axes
fn sync_axes_visibility(
    display: Res<DisplayMode>,
    mut axes_q: Query<&mut Visibility, With<CellAxes>>,
) {
    if !display.is_changed() { return; }
    let vis = if display.show_axes { Visibility::Inherited } else { Visibility::Hidden };
    for mut v in axes_q.iter_mut() {
        *v = vis;
    }
}


/// Debug/test hook: `CRYSTAL_VIEWER_AUTORENDER=<WxH>` fires one render
/// request N seconds after startup (before CRYSTAL_VIEWER_AUTOEXIT), so an
/// end-to-end offscreen render can be exercised headlessly: run with
/// `CRYSTAL_VIEWER_AUTORENDER=1280x720 CRYSTAL_VIEWER_AUTOEXIT=12` and check
/// that `render.png` was written. No-op when unset.
fn auto_render_system(
    time: Res<Time>,
    mut timer: Local<Option<Timer>>,
    mut fired: Local<bool>,
    mut settings: ResMut<RenderSettings>,
) {
    let Ok(spec) = std::env::var("CRYSTAL_VIEWER_AUTORENDER") else { return };
    if timer.is_none() {
        let delay: f32 = env::var("CRYSTAL_VIEWER_AUTO_RENDER_DELAY")
            .ok()
            .and_then(|v| v.trim().parse().ok())
            .unwrap_or(4.0);
        *timer = Some(Timer::from_seconds(delay.max(0.5), TimerMode::Once));
        if let Some((w, h)) = spec.split_once('x') {
            if let (Ok(w), Ok(h)) = (w.parse::<u32>(), h.parse::<u32>()) {
                settings.width = w;
                settings.height = h;
            }
        }
        // test hook: CRYSTAL_VIEWER_AUTOSSAO=0/1 overrides the AO toggle
        if let Ok(v) = std::env::var("CRYSTAL_VIEWER_AUTOSHADOWS") {
            settings.shadows_enabled = v.trim() != "0";
        }
    }
    if let Some(t) = timer.as_mut() {
        t.tick(time.delta());
        if !*fired && t.finished() && !settings.request
            && !settings.rendering.load(std::sync::atomic::Ordering::Relaxed) {
            *fired = true; // one-shot
            eprintln!("[viewer] auto-render request (CRYSTAL_VIEWER_AUTORENDER)");
            settings.request = true;
        }
    }
}

/// Debug/test hook: `CRYSTAL_VIEWER_AUTORENDER_UI=[file]` saves a screenshot
/// of the on-screen framebuffer 5 s after startup (default file
/// `render_ui.png`) — via `Screenshot::primary_window()` on a spawned
/// entity + `save_to_disk`. NOTE: the 3D scene is captured, but the egui
/// overlay is NOT in the capture (bevy_egui draws the UI into the window
/// surface after the screenshot point), so use this for scene state and a
/// macOS `screencapture` of the real window for the UI layout. No-op when
/// unset.
fn auto_ui_screenshot_system(
    time: Res<Time>,
    mut commands: Commands,
    mut timer: Local<Option<Timer>>,
    mut fired: Local<bool>,
) {
    let Ok(spec) = env::var("CRYSTAL_VIEWER_AUTORENDER_UI") else { return };
    if *fired {
        return;
    }
    if timer.is_none() {
        *timer = Some(Timer::from_seconds(5.0, TimerMode::Once));
    }
    if let Some(t) = timer.as_mut() {
        t.tick(time.delta());
        if t.finished() {
            *fired = true; // one-shot
            let file = if spec.trim().is_empty() {
                String::from("render_ui.png")
            } else {
                spec.trim().to_string()
            };
            commands
                .spawn(bevy::render::view::screenshot::Screenshot::primary_window())
                .observe(bevy::render::view::screenshot::save_to_disk(file.clone()));
            eprintln!("[viewer] UI screenshot -> {}", file);
        }
    }
}

/// Applies the live scene parameters (lights, ambient, SSAO, roughness,
/// tonemapping) to the running viewer whenever the render dialog edits them —
/// so what you see on screen IS the render (WYSIWYG). Runs on change only.
#[allow(clippy::too_many_arguments)]
fn apply_render_params(
    settings: Res<RenderSettings>,
    mut lights_q: Query<(&mut DirectionalLight, Option<&KeyLight>, Option<&FillLight>)>,
    mut ambient: ResMut<AmbientLight>,
    cam_q: Query<Entity, With<MainCamera>>,
    mut msaa_q: Query<&mut bevy::render::view::Msaa, With<MainCamera>>,
    mut tonemap_q: Query<&mut bevy::core_pipeline::tonemapping::Tonemapping, With<MainCamera>>,
    mut cam_full_q: Query<&mut Camera, With<MainCamera>>,
    picking: Option<Res<PickingState>>,
    mut materials: ResMut<Assets<StandardMaterial>>,
) {
    if !settings.is_changed() { return; }
    for (mut l, is_key, is_fill) in lights_q.iter_mut() {
        if is_key.is_some() {
            l.illuminance = settings.key_lux;
            l.shadows_enabled = settings.shadows_enabled;
        }
        if is_fill.is_some() { l.illuminance = settings.fill_lux; }
    }
    ambient.brightness = settings.ambient_lux;
    let Ok(cam) = cam_q.get_single() else { return };
    let want_msaa = match settings.msaa_samples {
        2 => bevy::render::view::Msaa::Sample2,
        // 8x is unsupported on this target format (Metal/WebGPU guarantee
        // only 1-4 samples for Rgba8UnormSrgb); clamp anything higher to 4x.
        4 | 8 => bevy::render::view::Msaa::Sample4,
        _ => bevy::render::view::Msaa::Off,
    };
    if let Ok(mut m) = msaa_q.get_mut(cam) {
        if *m != want_msaa { *m = want_msaa; }
    }
    if let Ok(mut c) = cam_full_q.get_mut(cam) {
        c.clear_color = bevy::render::camera::ClearColorConfig::Custom(
            Color::srgb(settings.bg_r, settings.bg_g, settings.bg_b));
    }
    if let Ok(mut t) = tonemap_q.get_mut(cam) {
        *t = settings.tonemap.to_bevy();
    }
    if let Some(p) = picking.as_ref() {
        for h in &p.atom_material_handles {
            if let Some(m) = materials.get_mut(h) {
                m.perceptual_roughness = settings.atom_roughness;
                m.metallic = settings.atom_metallic;
            }
        }
    }
}

// ─── Headless --build mode ───────────────────────────────────────────────────
//
// Usage:
//   crystal-viewer --build INPUT.json \
//       [--slab h,k,l,s,T[,u,v,basis,orth]]
//       [--slab-uv ui,uj,uk,vi,vj,vk]
//       [--vacuum axis,V[,pos]]
//       [--supercell x,y,z]
//       [--out OUT.json]
//
// Applies transforms in the given --order (default: slab → vacuum → supercell;
// vacuum must always follow slab when both are present).
// No window or GPU is opened; exits after writing the result JSON.
fn run_build_mode(args: &[String]) -> i32 {
    use crystal::{CrystalData, InPlaneBasis};

    let mut input: Option<String> = None;
    let mut slab_spec: Option<String> = None;
    let mut slab_uv_spec: Option<String> = None;
    let mut vacuum_spec: Option<String> = None;
    let mut supercell_spec: Option<String> = None;
    let mut out_path: Option<String> = None;
    let mut order_spec: Option<String> = None;
    let mut snap = false;

    let mut i = 2; // args[0]=bin, args[1]="--build"
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "--slab" => {
                slab_spec = match args.get(i + 1) {
                    Some(v) => { i += 2; Some(v.clone()) }
                    None => { eprintln!("viewer --build: missing value for --slab"); return 2; }
                }
            }
            "--slab-uv" => {
                slab_uv_spec = match args.get(i + 1) {
                    Some(v) => { i += 2; Some(v.clone()) }
                    None => { eprintln!("viewer --build: missing value for --slab-uv"); return 2; }
                }
            }
            "--vacuum" => {
                vacuum_spec = match args.get(i + 1) {
                    Some(v) => { i += 2; Some(v.clone()) }
                    None => { eprintln!("viewer --build: missing value for --vacuum"); return 2; }
                }
            }
            "--supercell" => {
                supercell_spec = match args.get(i + 1) {
                    Some(v) => { i += 2; Some(v.clone()) }
                    None => { eprintln!("viewer --build: missing value for --supercell"); return 2; }
                }
            }
            "--out" => {
                out_path = match args.get(i + 1) {
                    Some(v) => { i += 2; Some(v.clone()) }
                    None => { eprintln!("viewer --build: missing value for --out"); return 2; }
                }
            }
            "--order" => {
                order_spec = match args.get(i + 1) {
                    Some(v) => { i += 2; Some(v.clone()) }
                    None => { eprintln!("viewer --build: missing value for --order"); return 2; }
                }
            }
            "--snap" => {
                snap = true;
                i += 1;
            }
            s if s.starts_with('-') => {
                eprintln!("viewer --build: unknown flag: {s}");
                return 2;
            }
            s => {
                if input.is_some() {
                    eprintln!("viewer --build: unexpected argument: {s}");
                    return 2;
                }
                input = Some(s.to_string());
                i += 1;
            }
        }
    }

    // ── step order (default: slab, vacuum, supercell; vacuum must follow
    //    slab). Users may reorder slab/supercell; the state rules inside
    //    the builders (slab only on bulk, vacuum only on in-plane, no
    //    out-of-plane supercell on an in-plane state) are enforced at
    //    apply time. A slab step requires a vacuum step in the command
    //    (checked below), so an in-plane cell never reaches the export.
    let order_spec_provided = order_spec.is_some();
    let order: Vec<String> = match order_spec {
        Some(spec) => spec
            .split(',')
            .map(|s| s.trim().to_string())
            .filter(|s| !s.is_empty())
            .collect(),
        None => vec!["slab".into(), "vacuum".into(), "supercell".into()],
    };
    {
        let known = ["slab", "vacuum", "supercell"];
        for s in &order {
            if !known.contains(&s.as_str()) {
                eprintln!("viewer --build: --order step '{s}' must be one of: slab, vacuum, supercell");
                return 2;
            }
        }
        let unique: std::collections::HashSet<&String> = order.iter().collect();
        if unique.len() != order.len() {
            eprintln!("viewer --build: --order lists a step more than once");
            return 2;
        }
        let s_at = order.iter().position(|s| s == "slab");
        let v_at = order.iter().position(|s| s == "vacuum");
        if let (Some(s_pos), Some(v_pos)) = (s_at, v_at) {
            if v_pos < s_pos {
                eprintln!("viewer --build: --order: vacuum must come after slab");
                return 2;
            }
        }
    }

    // Command-level state rule: a slab cut produces an in-plane (non-periodic)
    // cell; the only valid exported crystal is a complete periodic cell, so a
    // slab step requires a vacuum step in the same command (not necessarily
    // adjacent — in-plane supercells may run in between). If --order is given,
    // both steps must actually be listed in it; otherwise an in-plane cell
    // would reach the export step. The in-plane-only supercell restriction
    // between slab and vacuum is enforced at apply time by build_supercell
    // (out-of-plane axis locked to 1 until a vacuum exists).
    let slab_step = slab_spec.is_some()
        && (!order_spec_provided || order.iter().any(|s| s == "slab"));
    let vacuum_step = vacuum_spec.is_some()
        && (!order_spec_provided || order.iter().any(|s| s == "vacuum"));
    if slab_step && !vacuum_step {
        eprintln!("viewer --build: --slab requires --vacuum: a slab cut alone leaves an in-plane, \
                   non-periodic cell; add --vacuum axis,V[,pos] so the output is a complete periodic cell.");
        return 2;
    }

    let input = match input {
        Some(p) => p,
        None => {
            eprintln!("viewer --build: missing input JSON file\nusage: crystal-viewer --build INPUT.json [options]");
            return 2;
        }
    };

    let mut data = match CrystalData::from_json(&input) {
        Ok(d) => d,
        Err(e) => { eprintln!("viewer --build: failed to read {input}: {e}"); return 1; }
    };

    // ── apply transforms in the requested order ──
    for step in &order {
        match step.as_str() {
            "slab" => {
                let spec = match &slab_spec { Some(s) => s, None => continue };
                let parts: Vec<&str> = spec.split(',').map(|s| s.trim()).collect();
                if parts.len() < 5 {
                    eprintln!("viewer --build: --slab expects h,k,l,s,T[,u,v,basis,orth]; \
                               s and T are required (got {n} field(s): {spec})",
                        n = parts.len());
                    return 2;
                }
                let mut p = slab::SlabParams::default();
                p.h = match parts[0].parse::<i32>() {
                    Ok(v) => v,
                    Err(_) => { eprintln!("viewer --build: --slab h must be an integer, got: {}", parts[0]); return 2; }
                };
                p.k = match parts[1].parse::<i32>() {
                    Ok(v) => v,
                    Err(_) => { eprintln!("viewer --build: --slab k must be an integer, got: {}", parts[1]); return 2; }
                };
                p.l = match parts[2].parse::<i32>() {
                    Ok(v) => v,
                    Err(_) => { eprintln!("viewer --build: --slab l must be an integer, got: {}", parts[2]); return 2; }
                };
                p.start_ang = match parts[3].parse::<f32>() {
                    Ok(v) => v,
                    Err(_) => { eprintln!("viewer --build: --slab s (start, Å) must be a number, got: {}", parts[3]); return 2; }
                };
                p.thickness_ang = match parts[4].parse::<f32>() {
                    Ok(v) => v,
                    Err(_) => { eprintln!("viewer --build: --slab T (thickness, Å) must be a number, got: {}", parts[4]); return 2; }
                };
                // Optional fields: empty string = skip (keep default).
                if parts.len() > 5 && !parts[5].is_empty() {
                    p.u = match parts[5].parse::<u8>() {
                        Ok(v) => v.max(1),
                        Err(_) => { eprintln!("viewer --build: --slab u must be a positive integer, got: {}", parts[5]); return 2; }
                    };
                }
                if parts.len() > 6 && !parts[6].is_empty() {
                    p.v = match parts[6].parse::<u8>() {
                        Ok(v) => v.max(1),
                        Err(_) => { eprintln!("viewer --build: --slab v must be a positive integer, got: {}", parts[6]); return 2; }
                    };
                }
                if parts.len() > 7 && !parts[7].is_empty() {
                    p.basis = match parts[7].parse::<u8>() {
                        Ok(v) => InPlaneBasis::from_u8(v),
                        Err(_) => { eprintln!("viewer --build: --slab basis must be 0, 1, or 2, got: {}", parts[7]); return 2; }
                    };
                }
                if parts.len() > 8 && !parts[8].is_empty() {
                    p.orth_idx = match parts[8].parse::<u8>() {
                        Ok(v) => v,
                        Err(_) => { eprintln!("viewer --build: --slab orth index must be an integer, got: {}", parts[8]); return 2; }
                    };
                }
                if let Some(uv) = &slab_uv_spec {
                    let uvp: Vec<&str> = uv.split(',').map(|s| s.trim()).collect();
                    if uvp.len() != 6 {
                        eprintln!("viewer --build: --slab-uv expects ui,uj,uk,vi,vj,vk, got: {uv}");
                        return 2;
                    }
                    let parse3 = |lo: usize| -> Result<[i32; 3], String> {
                        let mut arr = [0i32; 3];
                        for k in 0..3 {
                            arr[k] = uvp[lo + k].parse::<i32>().map_err(|_| "bad int".to_string())?;
                        }
                        Ok(arr)
                    };
                    match (parse3(0), parse3(3)) {
                        (Ok(uv), Ok(vv)) => { p.u_vec = Some(uv); p.v_vec = Some(vv); }
                        _ => { eprintln!("viewer --build: --slab-uv parse failed: {uv}"); return 2; }
                    }
                }
                // --snap: snap s to the nearest atomic layer. If s already sits
                // on a layer plane it is kept unchanged (manual mid-vacuum cuts
                // remain possible by omitting --snap).
                if snap {
                    if slab::slab_layer_at(&data, p.h, p.k, p.l, p.start_ang) {
                        eprintln!("viewer --build: --snap: s {:.4} A already on a layer plane; kept", p.start_ang);
                    } else {
                        let up = slab::slab_layer_snap(&data, p.h, p.k, p.l, p.start_ang, true);
                        let down = slab::slab_layer_snap(&data, p.h, p.k, p.l, p.start_ang, false);
                        match (up, down) {
                            (Some(u), Some(d)) => {
                                let snapped = if u - p.start_ang <= p.start_ang - d { u } else { d };
                                eprintln!("viewer --build: --snap: s snapped {:.4} -> {:.4} A (nearest layer)", p.start_ang, snapped);
                                p.start_ang = snapped;
                            }
                            (Some(u), None) => {
                                eprintln!("viewer --build: --snap: s snapped {:.4} -> {:.4} A (no layer below)", p.start_ang, u);
                                p.start_ang = u;
                            }
                            (None, Some(d)) => {
                                eprintln!("viewer --build: --snap: s snapped {:.4} -> {:.4} A (no layer above)", p.start_ang, d);
                                p.start_ang = d;
                            }
                            (None, None) => {
                                eprintln!("viewer --build: --snap: no layer found near s={:.4} A; kept", p.start_ang);
                            }
                        }
                    }
                }
                match slab::build_slab(&data, &p) {
                    Ok(d) => data = d,
                    Err(e) => { eprintln!("viewer --build: slab failed: {e}"); return 1; }
                }
            }
            "vacuum" => {
                let spec = match &vacuum_spec { Some(s) => s, None => continue };
                let parts: Vec<&str> = spec.split(',').map(|s| s.trim()).collect();
                if parts.len() < 2 {
                    eprintln!("viewer --build: --vacuum expects axis,V[,pos], got: {spec}");
                    return 2;
                }
                // Axis token: x/y/z (Cartesian intuition) or 1/2/3 (a/b/c).
                let axis: u8 = match parts[0].to_ascii_lowercase().as_str() {
                    "x" | "1" => 1,
                    "y" | "2" => 2,
                    "z" | "3" => 3,
                    _ => { eprintln!("viewer --build: --vacuum axis must be x, y, or z (or 1/2/3), got: {}", parts[0]); return 2; }
                };
                let thickness = match parts[1].parse::<f32>() {
                    Ok(v) if v.is_finite() => v,
                    _ => { eprintln!("viewer --build: --vacuum V (thickness, Å) must be a finite number, got: {}", parts[1]); return 2; }
                };
                // pos ∈ [0,1]: fraction of the vacuum below the slab.
                // 0 (default) = all vacuum on top (atoms at bottom).
                // 0.5 = vacuum split evenly. 1.0 = all vacuum below.
                let position = match parts.get(2) {
                    None => 0.0,
                    Some(s) if s.is_empty() => 0.0,
                    Some(s) => match s.parse::<f32>() {
                        Ok(v) if v.is_finite() => v.clamp(0.0, 1.0),
                        _ => { eprintln!("viewer --build: --vacuum pos (0..=1) must be a number, got: {s}"); return 2; }
                    },
                };
                let vp = slab::VacuumParams { axis, thickness_ang: thickness, both_sides: false, position };
                match slab::build_vacuum(&data, &vp) {
                    Ok(d) => data = d,
                    Err(e) => { eprintln!("viewer --build: vacuum failed: {e}"); return 1; }
                }
            }
            "supercell" => {
                let spec = match &supercell_spec { Some(s) => s, None => continue };
                let parts: Vec<&str> = spec.split(',').map(|s| s.trim()).collect();
                if parts.len() != 3 {
                    eprintln!("viewer --build: --supercell expects x,y,z, got: {spec}");
                    return 2;
                }
                let sp = slab::SupercellParams {
                    x: match parts[0].parse::<i32>() {
                        Ok(v) => v.max(1),
                        Err(_) => { eprintln!("viewer --build: --supercell x must be an integer, got: {}", parts[0]); return 2; }
                    },
                    y: match parts[1].parse::<i32>() {
                        Ok(v) => v.max(1),
                        Err(_) => { eprintln!("viewer --build: --supercell y must be an integer, got: {}", parts[1]); return 2; }
                    },
                    z: match parts[2].parse::<i32>() {
                        Ok(v) => v.max(1),
                        Err(_) => { eprintln!("viewer --build: --supercell z must be an integer, got: {}", parts[2]); return 2; }
                    },
                };
                match slab::build_supercell(&data, &sp) {
                    Ok(d) => data = d,
                    Err(e) => { eprintln!("viewer --build: supercell failed: {e}"); return 1; }
                }
            }
            _ => unreachable!(),
        }
    }

    // ── write output ──
    let out = out_path.unwrap_or_else(|| {
        let stem = std::path::Path::new(&input)
            .file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or("structure");
        let dir = std::path::Path::new(&input)
            .parent()
            .map(|p| p.to_string_lossy().into_owned())
            .filter(|s| !s.is_empty())
            .unwrap_or_else(|| ".".to_string());
        if dir == "." { format!("{stem}_built.json") } else { format!("{dir}/{stem}_built.json") }
    });

    if let Err(e) = data.write_to_file(&out) {
        eprintln!("viewer --build: failed to write {out}: {e}");
        return 1;
    }

    let lat = &data.lattice;
    println!("ok=true");
    println!("output={out}");
    println!("atoms={}", data.atoms.len());
    println!("lattice_a={:.4} lattice_b={:.4} lattice_c={:.4}", lat.a, lat.b, lat.c);
    0
}
