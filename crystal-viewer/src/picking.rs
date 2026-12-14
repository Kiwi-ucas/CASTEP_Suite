//! Picking via 3D→2D projection: project atoms to screen, pick nearest to cursor

use bevy::prelude::*;
use bevy::window::PrimaryWindow;
use bevy_egui::EguiContexts;
use crate::PanelRects;

#[derive(Resource)]
pub struct PickingState {
    pub selected: i32,
    pub hovered: i32,
    pub atom_positions: Vec<Vec3>,
    pub atom_material_handles: Vec<Handle<StandardMaterial>>,
    pub atom_entities: Vec<Entity>,
    pub parent_indices: Vec<usize>,
    pub click_start: Option<Vec2>,
    pub modified: bool,
}

impl PickingState {
    pub fn new(
        positions: Vec<Vec3>,
        handles: Vec<Handle<StandardMaterial>>,
        entities: Vec<Entity>,
        parent_indices: Vec<usize>,
    ) -> Self {
        Self {
            selected: -1, hovered: -1,
            atom_positions: positions,
            atom_material_handles: handles,
            atom_entities: entities,
            parent_indices,
            click_start: None,
            modified: false,
        }
    }

    /// Add new atom images (one or more from cell expansion) for a new parent atom
    pub fn add_images(
        &mut self,
        positions: Vec<Vec3>,
        handles: Vec<Handle<StandardMaterial>>,
        entities: Vec<Entity>,
        parent_idx: usize,
    ) {
        let n = positions.len();
        for entity in entities {
            self.atom_entities.push(entity);
        }
        for pos in positions {
            self.atom_positions.push(pos);
        }
        for handle in handles {
            self.atom_material_handles.push(handle);
        }
        for _ in 0..n {
            self.parent_indices.push(parent_idx);
        }
    }

}

fn build_mvp(cam_gt: &GlobalTransform, proj: &Projection) -> Mat4 {
    let view_mat = Mat4::from(cam_gt.affine().inverse());
    let proj_mat = match proj {
        Projection::Perspective(p) => perspective_mat(p.fov, p.aspect_ratio, p.near, p.far),
        Projection::Orthographic(o) => orthographic_mat(o),
    };
    proj_mat * view_mat
}

fn perspective_mat(fov: f32, aspect: f32, near: f32, far: f32) -> Mat4 {
    let tan_half = (fov * 0.5).tan();
    Mat4::from_cols(
        Vec4::new(1.0 / (aspect * tan_half), 0.0, 0.0, 0.0),
        Vec4::new(0.0, 1.0 / tan_half, 0.0, 0.0),
        Vec4::new(0.0, 0.0, -(far + near) / (far - near), -1.0),
        Vec4::new(0.0, 0.0, -(2.0 * far * near) / (far - near), 0.0),
    )
}

fn orthographic_mat(o: &OrthographicProjection) -> Mat4 {
    let hw = o.area.width() * 0.5;
    let hh = o.area.height() * 0.5;
    Mat4::from_cols(
        Vec4::new(1.0 / hw, 0.0, 0.0, 0.0),
        Vec4::new(0.0, 1.0 / hh, 0.0, 0.0),
        Vec4::new(0.0, 0.0, -2.0 / (o.far - o.near), 0.0),
        Vec4::new(0.0, 0.0, -(o.far + o.near) / (o.far - o.near), 1.0),
    )
}

fn nearest_atom(mvp: &Mat4, positions: &[Vec3], cursor: Vec2, vp_size: Vec2, max_dist: f32) -> i32 {
    let mut best: i32 = -1;
    let mut best_d2 = max_dist.powi(2);
    for (i, pos) in positions.iter().enumerate() {
        let clip = *mvp * pos.extend(1.0);
        if clip.w <= 0.0 { continue; }
        let sx = (clip.x / clip.w * 0.5 + 0.5) * vp_size.x;
        let sy = (1.0 - (clip.y / clip.w * 0.5 + 0.5)) * vp_size.y;
        let d2 = (sx - cursor.x).powi(2) + (sy - cursor.y).powi(2);
        if d2 < best_d2 { best_d2 = d2; best = i as i32; }
    }
    best
}

pub fn click_pick(
    mut picking: ResMut<PickingState>,
    mut bond_edit: ResMut<crate::BondEdit>,
    offsets: Res<crate::ImageOffsets>,
    mouse_btn: Res<ButtonInput<MouseButton>>,
    windows: Query<&Window, With<PrimaryWindow>>,
    camera_q: Query<(&Camera, &GlobalTransform, &Projection), With<crate::MainCamera>>,
    mut contexts: EguiContexts,
    panel_rects: Res<PanelRects>,
) {
    // Ignore 3D picks when the cursor is over an egui panel OR any egui
    // window/control (floating dialogs like the Render menu are not covered
    // by PanelRects — without this check, clicking e.g. "Close" would
    // click-pick atoms behind the dialog).
    let Some(ctx) = contexts.try_ctx_mut() else { return; };
    if over_egui_panel(ctx, &panel_rects) || ctx.wants_pointer_input() {
        if mouse_btn.just_pressed(MouseButton::Left) || mouse_btn.just_released(MouseButton::Left) {
            picking.click_start = None;
        }
        return;
    }
    let Ok(window) = windows.get_single() else { return };
    let Ok((camera, cam_gt, proj)) = camera_q.get_single() else { return };

    if mouse_btn.just_pressed(MouseButton::Left) {
        picking.click_start = window.cursor_position();
    }
    if mouse_btn.just_released(MouseButton::Left) {
        if let (Some(start), Some(end)) = (picking.click_start, window.cursor_position()) {
            if start.distance(end) < 5.0 {
                let vp = camera.logical_viewport_size().unwrap_or(
                    Vec2::new(window.width() as f32, window.height() as f32)
                );
                let mvp = build_mvp(cam_gt, proj);
                let click_dist = vp.y * 0.06;
                let hit = nearest_atom(&mvp, &picking.atom_positions, end, vp, click_dist);
                picking.selected = hit;
                if bond_edit.is_active() {
                    // Bond edit: two successive clicks define the two atoms of
                    // the bond. Keep BOTH the parent atom and the clicked
                    // periodic image (its fractional image offset): a periodic
                    // cell shows the same parent at many equivalent images, and
                    // the bond must connect the images the user actually
                    // clicked (two different images of the same parent count as
                    // two atoms).
                    if hit < 0 {
                        bond_edit.first = None;      // click on empty space cancels
                    } else if (hit as usize) < picking.parent_indices.len()
                        && (hit as usize) < offsets.0.len()
                    {
                        let idx = hit as usize;
                        let end = crate::BondEnd {
                            parent: picking.parent_indices[idx],
                            offset: offsets.0[idx].to_array(),
                        };
                        match bond_edit.first {
                            // Exactly the same displayed image twice → cancel.
                            Some(p) if p == end => bond_edit.first = None,
                            Some(p) => {
                                bond_edit.pending = Some((p, end));
                                bond_edit.first = None;
                            }
                            None => bond_edit.first = Some(end),
                        }
                    }
                } else if hit >= 0 {
                    let pos = picking.atom_positions[hit as usize];
                    println!("Selected atom {}: ({:.4}, {:.4}, {:.4})", hit, pos.x, pos.y, pos.z);
                }
            }
        }
        picking.click_start = None;
    }
}

pub fn hover_pick(
    mut picking: ResMut<PickingState>,
    windows: Query<&Window, With<PrimaryWindow>>,
    camera_q: Query<(&Camera, &GlobalTransform, &Projection), With<crate::MainCamera>>,
    mut contexts: EguiContexts,
    panel_rects: Res<PanelRects>,
) {
    // Don't update 3D hover when the cursor is over an egui panel or any
    // egui window/control (floating dialogs included).
    let Some(ctx) = contexts.try_ctx_mut() else { return; };
    if over_egui_panel(ctx, &panel_rects) || ctx.wants_pointer_input() {
        return;
    }
    if picking.click_start.is_some() { return; }
    let Ok(window) = windows.get_single() else { return };
    let Ok((camera, cam_gt, proj)) = camera_q.get_single() else { return };
    let cursor = match window.cursor_position() {
        Some(c) => c, None => { picking.hovered = -1; return; }
    };
    let vp = camera.logical_viewport_size().unwrap_or(
        Vec2::new(window.width() as f32, window.height() as f32)
    );
    let mvp = build_mvp(cam_gt, proj);
    let hover_dist = vp.y * 0.06;
    picking.hovered = nearest_atom(&mvp, &picking.atom_positions, cursor, vp, hover_dist);
}

pub fn highlight_atoms(
    picking: Res<PickingState>,
    bond_edit: Res<crate::BondEdit>,
    offsets: Res<crate::ImageOffsets>,
    mut materials: ResMut<Assets<StandardMaterial>>,
) {
    let sel_parent = if picking.selected >= 0 && (picking.selected as usize) < picking.parent_indices.len() {
        Some(picking.parent_indices[picking.selected as usize])
    } else { None };
    let hov_parent = if picking.hovered >= 0 && (picking.hovered as usize) < picking.parent_indices.len() {
        Some(picking.parent_indices[picking.hovered as usize])
    } else { None };
    // First endpoint of a pending bond — highlight exactly that displayed
    // image green (not every symmetry-equivalent image of its parent).
    let pend = bond_edit.first;

    for i in 0..picking.atom_material_handles.len() {
        let handle = &picking.atom_material_handles[i];
        let Some(mat) = materials.get_mut(handle) else { continue };
        let my_parent = if i < picking.parent_indices.len() {
            Some(picking.parent_indices[i])
        } else { None };
        let is_pending = pend.is_some_and(|p| {
            i < picking.parent_indices.len()
                && i < offsets.0.len()
                && p.matches_image(picking.parent_indices[i], offsets.0[i])
        });

        if is_pending {
            mat.emissive = LinearRgba::rgb(0.1, 0.9, 0.2);
        } else if sel_parent.is_some() && my_parent == sel_parent {
            mat.emissive = LinearRgba::rgb(1.0, 0.5, 0.1);
        } else if hov_parent.is_some() && my_parent == hov_parent {
            mat.emissive = LinearRgba::rgb(0.3, 0.3, 0.3);
        } else {
            mat.emissive = LinearRgba::BLACK;
        }
    }
}

fn over_egui_panel(ctx: &bevy_egui::egui::Context, panels: &PanelRects) -> bool {
    let pos = match ctx.input(|i| i.pointer.interact_pos()) {
        Some(p) => p,
        None => return false,
    };
    panels.left.map_or(false, |r| r.contains(pos))
        || panels.right.map_or(false, |r| r.contains(pos))
        || panels.bottom.map_or(false, |r| r.contains(pos))
}
