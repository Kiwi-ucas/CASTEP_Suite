//! castepsuite-mcp — MCP server exposing the CASTEP Suite headless CLI as MCP tools.
//!
//! Each tool shells out to the `CASTEP_Suite` Fortran binary (and, for
//! `build_structure`, the `crystal-viewer --build` headless builder) and
//! returns the CLI's machine-readable `ok=true/false` + `key=value` output.
//!
//! Configuration (environment variables):
//!   CASTEP_SUITE_BIN   path to the CASTEP_Suite binary (default: "CASTEP_Suite", resolved via PATH/CWD)
//!   CASTEP_VIEWER_BIN  path to the crystal-viewer release binary
//!                      (default: "crystal-viewer/target/release/crystal-viewer")
//!   CASTEP_MCP_WORKDIR base directory for resolving RELATIVE path arguments
//!                      (input/output files, prefixes, out dirs). When unset,
//!                      relative paths resolve against the server's own CWD
//!                      and CLI subprocesses inherit that CWD. Set it in the
//!                      DSH profile env so workspace-relative paths work no
//!                      matter where the server was launched from.

use rmcp::{
    handler::server::ServerHandler,
    model::{
        CallToolRequestParams, CallToolResult, CallToolResponse, ContentBlock, ErrorData,
        JsonObject, ListToolsResult, PaginatedRequestParams, ServerInfo, Tool, ToolsCapability,
        Implementation, ServerCapabilities,
    },
    service::RequestContext,
    RoleServer,
    ServiceExt,
    transport::stdio,
};
use serde_json::Value;
use std::sync::Arc;

// ── Configuration ────────────────────────────────────────────────────────────

fn suite_bin() -> String {
    std::env::var("CASTEP_SUITE_BIN").unwrap_or_else(|_| "CASTEP_Suite".to_string())
}

fn viewer_bin() -> String {
    std::env::var("CASTEP_VIEWER_BIN").unwrap_or_else(|_| {
        "crystal-viewer/target/release/crystal-viewer".to_string()
    })
}

// ── Process runner ───────────────────────────────────────────────────────────

/// Base directory for resolving relative path arguments: `CASTEP_MCP_WORKDIR`
/// when set (a DSH profile pins it to the project directory), otherwise the
/// server's own CWD. CLI subprocesses inherit this directory as well.
fn path_base() -> std::path::PathBuf {
    if let Ok(dir) = std::env::var("CASTEP_MCP_WORKDIR") {
        return std::path::PathBuf::from(dir);
    }
    std::env::current_dir().unwrap_or_default()
}

/// Resolve a path argument to an absolute path: relative paths are anchored
/// against `path_base()`; absolute paths pass through unchanged.
fn resolve_path(p: &str) -> String {
    if std::path::Path::new(p).is_absolute() {
        p.to_string()
    } else {
        path_base().join(p).to_string_lossy().into_owned()
    }
}

/// For required input paths: fail early with a clear, self-explanatory error
/// (showing where the path was resolved) when the file does not exist,
/// instead of letting the Fortran CLI fail with a cryptic message.
fn require_path(p: &str, label: &str, tool: &str) -> Result<String, CallToolResult> {
    let abs = resolve_path(p);
    if !std::path::Path::new(&abs).exists() {
        return Err(tool_err(&format!(
            "{tool}: {label} '{p}' not found (resolved to '{abs}' under workdir '{}'); pass an absolute path or set CASTEP_MCP_WORKDIR",
            path_base().display()
        )));
    }
    Ok(abs)
}

/// Run a command with args, return (exit_code, stdout, stderr).
async fn run_cmd(
    program: &str,
    args: &[String],
    timeout_secs: u64,
) -> Result<(i32, String, String), String> {
    use tokio::time::timeout;

    let mut cmd = tokio::process::Command::new(program);
    cmd.args(args)
        .stdout(std::process::Stdio::piped())
        .stderr(std::process::Stdio::piped());
    // Defense in depth: the CLI resolves its own internal relative paths
    // (e.g. default output names) against its CWD — pin it to the workdir.
    let base = path_base();
    if base.is_dir() {
        cmd.current_dir(base);
    }

    let fut = cmd.output();

    let out = timeout(
        std::time::Duration::from_secs(timeout_secs),
        fut,
    )
    .await
    .map_err(|_| format!("timed out after {timeout_secs}s running {program}"))?
    .map_err(|e| format!("failed to execute {program}: {e}"))?;

    let code = out.status.code().unwrap_or(-1);
    let stdout = String::from_utf8_lossy(&out.stdout).to_string();
    let stderr = String::from_utf8_lossy(&out.stderr).to_string();
    Ok((code, stdout, stderr))
}

/// Convert a CLI result into an MCP tool result.
/// CLI contract: exit 0 + "ok=true" in stdout = success; anything else = tool-level error.
fn cli_to_tool_result(
    code: i32,
    stdout: String,
    stderr: String,
    tool: &str,
) -> CallToolResult {
    let mut body = String::new();
    if !stdout.is_empty() {
        body.push_str(&stdout);
    }
    if !stderr.is_empty() {
        body.push_str("\n[stderr]\n");
        body.push_str(&stderr);
    }
    if code != 0 {
        body.push_str(&format!("\n[exit_code: {code}]"));
    }

    if code == 0 && stdout.contains("ok=true") {
        CallToolResult::success(vec![ContentBlock::text(body)])
    } else {
        CallToolResult::error(vec![ContentBlock::text(format!(
            "tool '{tool}' failed:\n{body}"
        ))])
    }
}

fn tool_err(msg: &str) -> CallToolResult {
    CallToolResult::error(vec![ContentBlock::text(msg.to_string())])
}

// ── Argument extraction helpers ─────────────────────────────────────────────

fn get_str(args: &Option<JsonObject>, key: &str) -> Option<String> {
    args.as_ref()?
        .get(key)?
        .as_str()
        .map(|s| s.to_string())
}

fn get_opt_str(args: &Option<JsonObject>, key: &str) -> Option<String> {
    args.as_ref()?
        .get(key)
        .and_then(|v| v.as_str())
        .map(|s| s.to_string())
}

fn get_opt_f64(args: &Option<JsonObject>, key: &str) -> Option<f64> {
    args.as_ref()?.get(key)?.as_f64()
}

fn get_opt_u32(args: &Option<JsonObject>, key: &str) -> Option<u32> {
    args.as_ref()?.get(key)?.as_u64().map(|v| v as u32)
}

/// Best-effort delete of intermediate temp files created during a
/// `build_structure` call. Failures are ignored — cleanup is a courtesy,
/// and a partial failure must not mask the real result.
fn remove_temp_files(paths: &[String]) {
    for p in paths {
        let _ = std::fs::remove_file(p);
    }
}

fn get_opt_bool(args: &Option<JsonObject>, key: &str) -> Option<bool> {
    args.as_ref()?.get(key).and_then(|v| v.as_bool())
}

fn push_str_flag(cmd: &mut Vec<String>, flag: &str, value: &str) {
    cmd.push(flag.to_string());
    cmd.push(value.to_string());
}

fn push_f64_flag(cmd: &mut Vec<String>, flag: &str, value: f64) {
    cmd.push(flag.to_string());
    cmd.push(format_num(value));
}

fn format_num(v: f64) -> String {
    if v == v.trunc() && v.abs() < 1e15 {
        format!("{}", v as i64)
    } else {
        format!("{v}")
    }
}

fn push_bool_flag(cmd: &mut Vec<String>, flag: &str, value: bool) {
    if value {
        cmd.push(flag.to_string());
    }
}

// ── Schema helpers ──────────────────────────────────────────────────────────

fn obj_schema(
    props: serde_json::Map<String, Value>,
    required: &[&str],
) -> Arc<JsonObject> {
    let v = serde_json::json!({
        "type": "object",
        "properties": props,
        "required": required,
    });
    Arc::new(v.as_object().unwrap().clone())
}

fn str_prop(desc: &str) -> Value {
    serde_json::json!({"type": "string", "description": desc})
}

fn num_prop(desc: &str) -> Value {
    serde_json::json!({"type": "number", "description": desc})
}

fn int_prop(desc: &str) -> Value {
    serde_json::json!({"type": "integer", "description": desc})
}

fn bool_prop(desc: &str) -> Value {
    serde_json::json!({"type": "boolean", "description": desc})
}

// ── Tool definitions ─────────────────────────────────────────────────────────

fn all_tools() -> Vec<Tool> {
    vec![
        Tool::new(
            "precastep",
            "Generate CASTEP .cell and .param input files from a structure file (CIF/PDB/cell). \
             Optional overrides for task, XC, cutoff, vdW, pseudopotential, k-points, SCF tol, \
             symmetry, spin, spectral task, CINEB structures, and output base name.",
            obj_schema(
                {
                    let m: JsonObject = [
                        ("input".to_string(), str_prop("Path to structure file (CIF, PDB, or .cell; relative paths resolve against CASTEP_MCP_WORKDIR or the server CWD)")),
                        ("task".to_string(), str_prop("Task type: 1-8 or name like PHONON, THERMODYNAMICS, SINGLEPOINT, GEOMETRYOPTIMISATION")),
                        ("xc".to_string(), str_prop("XC functional: PBE, PBEsol, HSE06, PBE0, r2scan")),
                        ("cutoff".to_string(), num_prop("Cutoff energy in eV")),
                        ("vdw".to_string(), str_prop("vdW correction: NONE, D2, D3, D4")),
                        ("pseudo".to_string(), str_prop("Pseudopotential: NCP19, C19MK2, SOC19")),
                        ("kpoint".to_string(), str_prop("K-point scheme: GAMMA, MONKHORST_PACK, MONKHORST_PACK_DEN")),
                        ("kgrid".to_string(), str_prop("K-point grid 'a,b,c'")),
                        ("scf".to_string(), num_prop("SCF energy tolerance in eV")),
                        ("sym".to_string(), str_prop("Symmetry: NONE or AUTO")),
                        ("spin".to_string(), bool_prop("Enable spin polarization")),
                        ("spectral".to_string(), str_prop("Spectral task: bandstructure or pdos")),
                        ("prod".to_string(), str_prop("Product structure file (CINEB)")),
                        ("interm".to_string(), str_prop("Intermediate structure file (CINEB)")),
                        ("out".to_string(), str_prop("Output base name (without extension)")),
                    ].into_iter().collect();
                    m
                },
                &["input"],
            ),
        ),
        Tool::new(
            "bands",
            "Analyze band structure from a .bands file. Returns ok=true plus CSV when requested.",
            obj_schema(
                {
                    let m: JsonObject = [
                        ("input".to_string(), str_prop("Path to .bands file (relative paths resolve against CASTEP_MCP_WORKDIR or the server CWD)")),
                        ("smear".to_string(), num_prop("Gaussian smearing in eV (default 0.1)")),
                        ("csv".to_string(), str_prop("Write CSV to this path")),
                    ].into_iter().collect();
                    m
                },
                &["input"],
            ),
        ),
        Tool::new(
            "dos",
            "Analyze total DOS from a .bands file. Returns ok=true plus CSV when requested.",
            obj_schema(
                {
                    let m: JsonObject = [
                        ("input".to_string(), str_prop("Path to .bands file (relative paths resolve against CASTEP_MCP_WORKDIR or the server CWD)")),
                        ("smear".to_string(), num_prop("Gaussian smearing in eV (default 0.1)")),
                        ("csv".to_string(), str_prop("Write CSV to this path")),
                    ].into_iter().collect();
                    m
                },
                &["input"],
            ),
        ),
        Tool::new(
            "pdos",
            "Analyze projected DOS. Expects <prefix>.bands and <prefix>.pdos_bin files.",
            obj_schema(
                {
                    let m: JsonObject = [
                        ("prefix".to_string(), str_prop("File prefix (without extension), e.g. 'Cu' for Cu.bands + Cu.pdos_bin")),
                        ("smear".to_string(), num_prop("Gaussian smearing in eV (default 0.1)")),
                        ("csv".to_string(), str_prop("Write CSV to this path")),
                    ].into_iter().collect();
                    m
                },
                &["prefix"],
            ),
        ),
        Tool::new(
            "phonon_dos",
            "Analyze phonon DOS from a .phonon file. Returns ok=true plus CSV when requested.",
            obj_schema(
                {
                    let m: JsonObject = [
                        ("input".to_string(), str_prop("Path to .phonon file (relative paths resolve against CASTEP_MCP_WORKDIR or the server CWD)")),
                        ("smear".to_string(), num_prop("Gaussian smearing in cm^-1")),
                        ("csv".to_string(), str_prop("Write CSV to this path")),
                    ].into_iter().collect();
                    m
                },
                &["input"],
            ),
        ),
        Tool::new(
            "ir",
            "Analyze IR absorption spectrum from a .castep file. Returns ok=true plus CSV when requested.",
            obj_schema(
                {
                    let m: JsonObject = [
                        ("input".to_string(), str_prop("Path to .castep file (relative paths resolve against CASTEP_MCP_WORKDIR or the server CWD)")),
                        ("smear".to_string(), num_prop("Gaussian smearing in cm^-1")),
                        ("csv".to_string(), str_prop("Write CSV to this path")),
                    ].into_iter().collect();
                    m
                },
                &["input"],
            ),
        ),
        Tool::new(
            "raman",
            "Analyze Raman spectrum from a .castep file. Returns ok=true plus CSV when requested.",
            obj_schema(
                {
                    let m: JsonObject = [
                        ("input".to_string(), str_prop("Path to .castep file (relative paths resolve against CASTEP_MCP_WORKDIR or the server CWD)")),
                        ("smear".to_string(), num_prop("Gaussian smearing in cm^-1")),
                        ("csv".to_string(), str_prop("Write CSV to this path")),
                    ].into_iter().collect();
                    m
                },
                &["input"],
            ),
        ),
        Tool::new(
            "thermo",
            "Compute thermodynamic functions E(T), S(T), F(T), Cv(T) from a .phonon file.",
            obj_schema(
                {
                    let m: JsonObject = [
                        ("input".to_string(), str_prop("Path to .phonon file (relative paths resolve against CASTEP_MCP_WORKDIR or the server CWD)")),
                        ("tmin".to_string(), num_prop("Minimum temperature in K")),
                        ("tmax".to_string(), num_prop("Maximum temperature in K")),
                        ("npts".to_string(), int_prop("Number of temperature points")),
                        ("csv".to_string(), str_prop("Write CSV to this path")),
                    ].into_iter().collect();
                    m
                },
                &["input"],
            ),
        ),
        Tool::new(
            "polarizability",
            "Compute static polarizability via AIMD polarization fluctuation. \
             Requires a .castep file (lattice + epsilon_inf) and a CP2K dipole trajectory directory.",
            obj_schema(
                {
                    let m: JsonObject = [
                        ("castep".to_string(), str_prop("Path to .castep file (relative paths resolve against CASTEP_MCP_WORKDIR or the server CWD)")),
                        ("cp2k_dir".to_string(), str_prop("Path to CP2K dipole trajectory directory (relative paths resolve against CASTEP_MCP_WORKDIR or the server CWD)")),
                        ("temp".to_string(), num_prop("Temperature in K")),
                        ("dt".to_string(), num_prop("MD time step in fs")),
                    ].into_iter().collect();
                    m
                },
                &["castep", "cp2k_dir"],
            ),
        ),
        Tool::new(
            "frozen_phonon",
            "Run a frozen phonon scan: generates .cell/.param displacement sets from a .phonon file.",
            obj_schema(
                {
                    let m: JsonObject = [
                        ("input".to_string(), str_prop("Path to .phonon file (relative paths resolve against CASTEP_MCP_WORKDIR or the server CWD)")),
                        ("mode".to_string(), int_prop("Phonon mode index to displace")),
                        ("xc".to_string(), str_prop("XC functional")),
                        ("cutoff".to_string(), num_prop("Cutoff energy in eV")),
                        ("out_dir".to_string(), str_prop("Output directory for displacement sets")),
                    ].into_iter().collect();
                    m
                },
                &["input"],
            ),
        ),
        Tool::new(
            "convert",
            "Convert a structure file to another format (cif, pdb, or cell).",
            obj_schema(
                {
                    let m: JsonObject = [
                        ("input".to_string(), str_prop("Path to input structure file")),
                        ("to".to_string(), str_prop("Target format: cif, pdb, or cell")),
                        ("out".to_string(), str_prop("Output file path")),
                    ].into_iter().collect();
                    m
                },
                &["input", "to"],
            ),
        ),
        Tool::new(
            "structure_json",
            "Convert a structure file (CIF/PDB/cell) to the viewer JSON format.",
            obj_schema(
                {
                    let m: JsonObject = [
                        ("input".to_string(), str_prop("Path to structure file")),
                        ("out".to_string(), str_prop("Output JSON file path")),
                    ].into_iter().collect();
                    m
                },
                &["input"],
            ),
        ),
        Tool::new(
            "structure_export",
            "Export a viewer JSON file to CIF, PDB, or CASTEP .cell format.",
            obj_schema(
                {
                    let m: JsonObject = [
                        ("input".to_string(), str_prop("Path to viewer JSON file")),
                        ("to".to_string(), str_prop("Target format: cif, pdb, or cell")),
                        ("out".to_string(), str_prop("Output file path")),
                    ].into_iter().collect();
                    m
                },
                &["input", "to"],
            ),
        ),
        Tool::new(
            "build_structure",
            "Generate a slab/vacuum/supercell structure headlessly using the viewer's \
             builders. Steps run in the order given by 'order' (default \
             slab,vacuum,supercell; vacuum must come after slab; on an in-plane \
             cell only the two in-plane supercell axes may be enlarged). \
             Optionally exports to CIF/PDB/cell (output extension determines format).",
            obj_schema(
                {
                    let m: JsonObject = [
                        ("input".to_string(), str_prop("Path to structure file (CIF/PDB/cell/JSON)")),
                        ("slab".to_string(), str_prop("Slab spec: 'h,k,l,s,T[,u,v,basis,orth]' (s,T in Angstrom; T = layer span, N = round(T/d)+1 layers, T<=0 -> 1 layer; the slab cell c' = (N-1)*d_true, i.e. 0 for a single layer — the vacuum step stands the c-axis up to c = c' + V; basis 0=primitive, 1=orthogonal, 2=conventional). The h,k,l are relative to the CURRENT cell at the time the slab step runs: with the default order a preceding supercell step changes what (hkl) refers to, e.g. supercell(2,2,1) then slab(1,1,1) cuts the original (112). Order the steps accordingly. A slab step REQUIRES a vacuum step in the same command (not necessarily adjacent) so the output is a complete periodic cell; a supercell step between slab and vacuum may only expand the two in-plane axes (out-of-plane axis = 1).")),
                        ("slab_uv".to_string(), str_prop("Explicit in-plane vectors: 'ui,uj,uk,vi,vj,vk' (overrides basis x U/V)")),
                        ("vacuum".to_string(), str_prop("Vacuum spec: 'axis,V[,pos]' (axis x/y/z = a/b/c; V in Angstrom; pos in [0,1] = fraction of the vacuum below the structure, default 0 = structure at the bottom, 0.5 = centered)")),
                        ("snap".to_string(), bool_prop("If true, snap the slab start s to the nearest atomic layer plane (slab step only; without this flag s is used as-is, allowing manual mid-vacuum cuts)")),
                        ("supercell".to_string(), str_prop("Supercell spec: 'x,y,z' (integer multipliers)")),
                        ("order".to_string(), str_prop("Application order of the provided steps: comma-separated subset of 'slab', 'vacuum', 'supercell' (default: slab, vacuum, supercell). Vacuum must come after slab.")),
                        ("out".to_string(), str_prop("Output file path (extension: .json, .cif, .pdb, or .cell; default <input_stem>_built.json)")),
                    ].into_iter().collect();
                    m
                },
                &["input"],
            ),
        ),
    ]
}

// ── Tool handlers ────────────────────────────────────────────────────────────

async fn handle_precastep(args: &Option<JsonObject>) -> CallToolResult {
    let bin = suite_bin();
    let input = match get_str(args, "input") {
        Some(v) => match require_path(&v, "input", "precastep") {
            Ok(p) => p,
            Err(e) => return e,
        },
        None => return tool_err("precastep: missing required argument 'input'"),
    };

    let mut cmd = vec!["precastep".to_string(), input];
    if let Some(v) = get_opt_str(args, "task") {
        push_str_flag(&mut cmd, "--task", &v);
    }
    if let Some(v) = get_opt_str(args, "xc") {
        push_str_flag(&mut cmd, "--xc", &v);
    }
    if let Some(v) = get_opt_f64(args, "cutoff") {
        push_f64_flag(&mut cmd, "--cutoff", v);
    }
    if let Some(v) = get_opt_str(args, "vdw") {
        push_str_flag(&mut cmd, "--vdw", &v);
    }
    if let Some(v) = get_opt_str(args, "pseudo") {
        push_str_flag(&mut cmd, "--pseudo", &v);
    }
    if let Some(v) = get_opt_str(args, "kpoint") {
        push_str_flag(&mut cmd, "--kpoint", &v);
    }
    if let Some(v) = get_opt_str(args, "kgrid") {
        push_str_flag(&mut cmd, "--kgrid", &v);
    }
    if let Some(v) = get_opt_f64(args, "scf") {
        push_f64_flag(&mut cmd, "--scf", v);
    }
    if let Some(v) = get_opt_str(args, "sym") {
        push_str_flag(&mut cmd, "--sym", &v);
    }
    if get_opt_bool(args, "spin") == Some(true) {
        push_bool_flag(&mut cmd, "--spin", true);
    }
    if let Some(v) = get_opt_str(args, "spectral") {
        push_str_flag(&mut cmd, "--spectral", &v);
    }
    if let Some(v) = get_opt_str(args, "prod") {
        push_str_flag(&mut cmd, "--prod", &resolve_path(&v));
    }
    if let Some(v) = get_opt_str(args, "interm") {
        push_str_flag(&mut cmd, "--interm", &resolve_path(&v));
    }
    if let Some(v) = get_opt_str(args, "out") {
        push_str_flag(&mut cmd, "--out", &resolve_path(&v));
    }

    match run_cmd(&bin, &cmd, 120).await {
        Ok((code, stdout, stderr)) => cli_to_tool_result(code, stdout, stderr, "precastep"),
        Err(e) => tool_err(&e),
    }
}

/// Generic handler for single-input analysis tools: bands, dos, phonon_dos, ir, raman, thermo
async fn run_analysis_cmd(
    args: &Option<JsonObject>,
    tool_name: &str,
) -> CallToolResult {
    let bin = suite_bin();
    let input = match get_str(args, "input") {
        Some(v) => match require_path(&v, "input", tool_name) {
            Ok(p) => p,
            Err(e) => return e,
        },
        None => return tool_err(&format!("{tool_name}: missing required argument 'input'")),
    };

    let mut cmd = vec![tool_name.to_string(), input];

    if let Some(v) = get_opt_f64(args, "smear") {
        push_f64_flag(&mut cmd, "--smear", v);
    }
    if let Some(v) = get_opt_str(args, "csv") {
        push_str_flag(&mut cmd, "--csv", &resolve_path(&v));
    }
    if let Some(v) = get_opt_f64(args, "tmin") {
        push_f64_flag(&mut cmd, "--tmin", v);
    }
    if let Some(v) = get_opt_f64(args, "tmax") {
        push_f64_flag(&mut cmd, "--tmax", v);
    }
    if let Some(v) = get_opt_u32(args, "npts") {
        cmd.push("--npts".to_string());
        cmd.push(v.to_string());
    }

    let timeout = if matches!(tool_name, "thermo") { 300 } else { 120 };

    match run_cmd(&bin, &cmd, timeout).await {
        Ok((code, stdout, stderr)) => cli_to_tool_result(code, stdout, stderr, tool_name),
        Err(e) => tool_err(&e),
    }
}

async fn handle_pdos(args: &Option<JsonObject>) -> CallToolResult {
    let bin = suite_bin();
    let prefix = match get_str(args, "prefix") {
        Some(v) => resolve_path(&v),
        None => return tool_err("pdos: missing required argument 'prefix'"),
    };
    // Pre-check the .bands file so a workdir mismatch fails with a clear
    // message instead of the CLI's cryptic parse error.
    let bands = format!("{prefix}.bands");
    if !std::path::Path::new(&bands).exists() {
        return tool_err(&format!(
            "pdos: '{bands}' not found under workdir '{}'; pass an absolute prefix or set CASTEP_MCP_WORKDIR",
            path_base().display()
        ));
    }

    let mut cmd = vec!["pdos".to_string(), prefix];
    if let Some(v) = get_opt_f64(args, "smear") {
        push_f64_flag(&mut cmd, "--smear", v);
    }
    if let Some(v) = get_opt_str(args, "csv") {
        push_str_flag(&mut cmd, "--csv", &resolve_path(&v));
    }

    match run_cmd(&bin, &cmd, 120).await {
        Ok((code, stdout, stderr)) => cli_to_tool_result(code, stdout, stderr, "pdos"),
        Err(e) => tool_err(&e),
    }
}

async fn handle_polarizability(args: &Option<JsonObject>) -> CallToolResult {
    let bin = suite_bin();
    let castep = match get_str(args, "castep") {
        Some(v) => match require_path(&v, "castep", "polarizability") {
            Ok(p) => p,
            Err(e) => return e,
        },
        None => return tool_err("polarizability: missing required argument 'castep'"),
    };
    let cp2k_dir = match get_str(args, "cp2k_dir") {
        Some(v) => match require_path(&v, "cp2k_dir", "polarizability") {
            Ok(p) => p,
            Err(e) => return e,
        },
        None => return tool_err("polarizability: missing required argument 'cp2k_dir'"),
    };

    let mut cmd = vec![
        "polarizability".to_string(),
        castep,
        cp2k_dir,
    ];
    if let Some(v) = get_opt_f64(args, "temp") {
        push_f64_flag(&mut cmd, "--temp", v);
    }
    if let Some(v) = get_opt_f64(args, "dt") {
        push_f64_flag(&mut cmd, "--dt", v);
    }

    match run_cmd(&bin, &cmd, 300).await {
        Ok((code, stdout, stderr)) => {
            cli_to_tool_result(code, stdout, stderr, "polarizability")
        }
        Err(e) => tool_err(&e),
    }
}

async fn handle_frozen_phonon(args: &Option<JsonObject>) -> CallToolResult {
    let bin = suite_bin();
    let input = match get_str(args, "input") {
        Some(v) => match require_path(&v, "input", "frozen_phonon") {
            Ok(p) => p,
            Err(e) => return e,
        },
        None => return tool_err("frozen_phonon: missing required argument 'input'"),
    };

    let mut cmd = vec!["frozen_phonon".to_string(), input];
    if let Some(v) = get_opt_u32(args, "mode") {
        cmd.push("--mode".to_string());
        cmd.push(v.to_string());
    }
    if let Some(v) = get_opt_str(args, "xc") {
        push_str_flag(&mut cmd, "--xc", &v);
    }
    if let Some(v) = get_opt_f64(args, "cutoff") {
        push_f64_flag(&mut cmd, "--cutoff", v);
    }
    if let Some(v) = get_opt_str(args, "out_dir") {
        push_str_flag(&mut cmd, "--out", &resolve_path(&v));
    }

    match run_cmd(&bin, &cmd, 120).await {
        Ok((code, stdout, stderr)) => {
            cli_to_tool_result(code, stdout, stderr, "frozen_phonon")
        }
        Err(e) => tool_err(&e),
    }
}

async fn handle_convert(args: &Option<JsonObject>) -> CallToolResult {
    let bin = suite_bin();
    let input = match get_str(args, "input") {
        Some(v) => match require_path(&v, "input", "convert") {
            Ok(p) => p,
            Err(e) => return e,
        },
        None => return tool_err("convert: missing required argument 'input'"),
    };
    let to = match get_str(args, "to") {
        Some(v) => v,
        None => return tool_err("convert: missing required argument 'to'"),
    };

    let mut cmd = vec!["convert".to_string(), input, "--to".to_string(), to];
    if let Some(v) = get_opt_str(args, "out") {
        push_str_flag(&mut cmd, "--out", &resolve_path(&v));
    }

    match run_cmd(&bin, &cmd, 30).await {
        Ok((code, stdout, stderr)) => cli_to_tool_result(code, stdout, stderr, "convert"),
        Err(e) => tool_err(&e),
    }
}

async fn handle_structure_json(args: &Option<JsonObject>) -> CallToolResult {
    let bin = suite_bin();
    let input = match get_str(args, "input") {
        Some(v) => match require_path(&v, "input", "structure_json") {
            Ok(p) => p,
            Err(e) => return e,
        },
        None => return tool_err("structure_json: missing required argument 'input'"),
    };

    let mut cmd = vec!["structure_json".to_string(), input];
    if let Some(v) = get_opt_str(args, "out") {
        push_str_flag(&mut cmd, "--out", &resolve_path(&v));
    }

    match run_cmd(&bin, &cmd, 30).await {
        Ok((code, stdout, stderr)) => {
            cli_to_tool_result(code, stdout, stderr, "structure_json")
        }
        Err(e) => tool_err(&e),
    }
}

async fn handle_structure_export(args: &Option<JsonObject>) -> CallToolResult {
    let bin = suite_bin();
    let input = match get_str(args, "input") {
        Some(v) => match require_path(&v, "input", "structure_export") {
            Ok(p) => p,
            Err(e) => return e,
        },
        None => return tool_err("structure_export: missing required argument 'input'"),
    };
    let to = match get_str(args, "to") {
        Some(v) => v,
        None => return tool_err("structure_export: missing required argument 'to'"),
    };

    let mut cmd = vec!["structure_export".to_string(), input, "--to".to_string(), to];
    if let Some(v) = get_opt_str(args, "out") {
        push_str_flag(&mut cmd, "--out", &resolve_path(&v));
    }

    match run_cmd(&bin, &cmd, 30).await {
        Ok((code, stdout, stderr)) => {
            cli_to_tool_result(code, stdout, stderr, "structure_export")
        }
        Err(e) => tool_err(&e),
    }
}

/// build_structure: structure -> [slab -> vacuum -> supercell] -> optional export
async fn handle_build_structure(args: &Option<JsonObject>) -> CallToolResult {
    let input = match get_str(args, "input") {
        Some(v) => match require_path(&v, "input", "build_structure") {
            Ok(p) => p,
            Err(e) => return e,
        },
        None => return tool_err("build_structure: missing required argument 'input'"),
    };

    let bin = suite_bin();
    let viewer = viewer_bin();

    // Intermediate files we create (temp JSON input, intermediate build JSON)
    // are removed when done — on both success and failure paths.
    let mut temp_files: Vec<String> = Vec::new();

    // Step 1: ensure we have a JSON input
    let json_path: String;
    if input.ends_with(".json") {
        json_path = input.clone();
    } else {
        let stem = std::path::Path::new(&input)
            .file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or("structure");
        let json_path_tmp = format!("/tmp/castep_mcp_{stem}_{}.json", std::process::id());
        temp_files.push(json_path_tmp.clone());
        let sj_cmd = vec![
            "structure_json".to_string(),
            input.clone(),
            "--out".to_string(),
            json_path_tmp.clone(),
        ];
        match run_cmd(&bin, &sj_cmd, 30).await {
            Ok((code, _stdout, _stderr)) if code == 0 => {
                json_path = json_path_tmp;
            }
            Ok((code, _stdout, stderr)) => {
                remove_temp_files(&temp_files);
                return tool_err(&format!(
                    "build_structure: structure_json failed (rc={code}): {stderr}"
                ));
            }
            Err(e) => {
                remove_temp_files(&temp_files);
                return tool_err(&e);
            }
        }
    }

    // Step 2: run viewer --build
    let mut vcmd: Vec<String> = vec!["--build".to_string(), json_path.clone()];

    if let Some(v) = get_opt_str(args, "slab") {
        vcmd.push("--slab".to_string());
        vcmd.push(v);
    }
    if let Some(v) = get_opt_str(args, "slab_uv") {
        vcmd.push("--slab-uv".to_string());
        vcmd.push(v);
    }
    if let Some(v) = get_opt_str(args, "vacuum") {
        vcmd.push("--vacuum".to_string());
        vcmd.push(v);
    }
    if let Some(v) = get_opt_str(args, "supercell") {
        vcmd.push("--supercell".to_string());
        vcmd.push(v);
    }
    if let Some(v) = get_opt_str(args, "order") {
        vcmd.push("--order".to_string());
        vcmd.push(v);
    }
    if get_opt_bool(args, "snap").unwrap_or(false) {
        vcmd.push("--snap".to_string());
    }

    let out_path = resolve_path(
        &get_opt_str(args, "out").unwrap_or_else(|| {
            let stem = std::path::Path::new(&input)
                .file_stem()
                .and_then(|s| s.to_str())
                .unwrap_or("structure");
            format!("{stem}_built.json")
        }),
    );

    let out_ext = std::path::Path::new(&out_path)
        .extension()
        .and_then(|s| s.to_str())
        .unwrap_or("json")
        .to_string();

    // Determine the viewer output: if final ext is json, write directly; otherwise
    // write intermediate JSON then export.
    let viewer_out: String;
    if out_ext == "json" {
        viewer_out = out_path.clone();
        vcmd.push("--out".to_string());
        vcmd.push(viewer_out.clone());
    } else {
        let stem = std::path::Path::new(&out_path)
            .file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or("structure");
        viewer_out = format!("/tmp/castep_mcp_{stem}_built_{}.json", std::process::id());
        temp_files.push(viewer_out.clone());
        vcmd.push("--out".to_string());
        vcmd.push(viewer_out.clone());
    }

    match run_cmd(&viewer, &vcmd, 60).await {
        Ok((code, stdout, stderr)) => {
            if code != 0 || !stdout.contains("ok=true") {
                remove_temp_files(&temp_files);
                return tool_err(&format!(
                    "build_structure: viewer --build failed (rc={code}):\n{stdout}\n{stderr}"
                ));
            }
        }
        Err(e) => {
            remove_temp_files(&temp_files);
            return tool_err(&e);
        }
    }

    // Step 3: if output is not JSON, run structure_export
    let mut result = String::from("ok=true\n");
    if out_ext == "json" {
        result.push_str(&format!("output={out_path}\n"));
    } else {
        let to_format = match out_ext.as_str() {
            "cif" => "cif",
            "pdb" => "pdb",
            "cell" => "cell",
            other => {
                remove_temp_files(&temp_files);
                return tool_err(&format!(
                    "build_structure: unsupported output extension '.{other}' \
                     (use .json, .cif, .pdb, or .cell)"
                ))
            }
        };
        let ecmd = vec![
            "structure_export".to_string(),
            viewer_out.clone(),
            "--to".to_string(),
            to_format.to_string(),
            "--out".to_string(),
            out_path.clone(),
        ];
        match run_cmd(&bin, &ecmd, 30).await {
            Ok((code, _stdout, _stderr)) if code == 0 => {
                result.push_str(&format!("output={out_path}\n"));
            }
            Ok((code, _stdout, stderr)) => {
                remove_temp_files(&temp_files);
                return tool_err(&format!(
                    "build_structure: structure_export failed (rc={code}): {stderr}"
                ));
            }
            Err(e) => {
                remove_temp_files(&temp_files);
                return tool_err(&e);
            }
        }
    }

    remove_temp_files(&temp_files);
    CallToolResult::success(vec![ContentBlock::text(result)])
}

// ── MCP server ───────────────────────────────────────────────────────────────

struct CastepMcp;

impl ServerHandler for CastepMcp {
    fn get_info(&self) -> ServerInfo {
        let mut caps = ServerCapabilities::default();
        caps.tools = Some(ToolsCapability::default());
        ServerInfo::new(caps)
            .with_server_info(Implementation::new("castepsuite", env!("CARGO_PKG_VERSION")))
    }

    async fn list_tools(
        &self,
        _request: Option<PaginatedRequestParams>,
        _context: RequestContext<RoleServer>,
    ) -> Result<ListToolsResult, ErrorData> {
        Ok(ListToolsResult {
            tools: all_tools(),
            ..Default::default()
        })
    }

    async fn call_tool(
        &self,
        request: CallToolRequestParams,
        _context: RequestContext<RoleServer>,
    ) -> Result<CallToolResponse, ErrorData> {
        let name = request.name.as_ref();
        let args = &request.arguments;

        let result: CallToolResult = match name {
            "precastep" => handle_precastep(args).await,
            "bands" => run_analysis_cmd(args, "bands").await,
            "dos" => run_analysis_cmd(args, "dos").await,
            "pdos" => handle_pdos(args).await,
            "phonon_dos" => run_analysis_cmd(args, "phonon_dos").await,
            "ir" => run_analysis_cmd(args, "ir").await,
            "raman" => run_analysis_cmd(args, "raman").await,
            "thermo" => run_analysis_cmd(args, "thermo").await,
            "polarizability" => handle_polarizability(args).await,
            "frozen_phonon" => handle_frozen_phonon(args).await,
            "convert" => handle_convert(args).await,
            "structure_json" => handle_structure_json(args).await,
            "structure_export" => handle_structure_export(args).await,
            "build_structure" => handle_build_structure(args).await,
            _ => tool_err(&format!(
                "unknown tool '{name}'. Available: precastep, bands, dos, pdos, \
                 phonon_dos, ir, raman, thermo, polarizability, frozen_phonon, \
                 convert, structure_json, structure_export, build_structure"
            )),
        };

        Ok(result.into())
    }
}

// ── Entry point ──────────────────────────────────────────────────────────────

#[tokio::main]
async fn main() -> Result<(), Box<dyn std::error::Error>> {
    let (stdin, stdout) = stdio();
    let service = CastepMcp.serve((stdin, stdout)).await.map_err(|e| {
        eprintln!("castepsuite-mcp: initialization failed: {e}");
        e.to_string()
    })?;

    eprintln!(
        "castepsuite-mcp: serving on stdio (CASTEP_SUITE_BIN={}, CASTEP_VIEWER_BIN={})",
        suite_bin(),
        viewer_bin()
    );

    service.waiting().await?;
    Ok(())
}
