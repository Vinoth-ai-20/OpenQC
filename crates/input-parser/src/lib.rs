//! Gaussian-style `.gjf` / `.com` input deck parser and validator.

use basis_sets::BasisConvention;
use dft_core::{GridLevel, XcFunctional};
use geometry_optimizer::{
    InternalPrimitive, IrcDirection, ModRedundantAction, ModRedundantSpec, OptAlgorithm,
    OptThresholdPreset, ScanMode,
};
use molecule_model::{Atom, Molecule};
use quantum_types::{ANGSTROM_TO_BOHR, Charge, Element, EngineError, Result, SpinMultiplicity};
use scf_core::RhfConfig;
use serde::{Deserialize, Serialize};
use solvation::{PcmConfig, PcmKind};

/// Verbosity level requested by `#`, `#N`, `#T`, or `#P`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum OutputVerbosity {
    Terse,
    #[default]
    Normal,
    Printed,
}

/// Parsed Link 0 (`%`) directives.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct Link0Directives {
    pub memory_spec: Option<String>,
    pub nproc_shared: Option<usize>,
    pub chk_file: Option<String>,
    pub old_chk_file: Option<String>,
    pub no_save: bool,
}

/// ESP grid fitting scheme requested via `Pop=(CHELPG|MK)`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum EspChargeKind {
    ChelpG,
    MerzKollman,
}

/// Optional density-fitting / resolution-of-the-identity mode (default: conventional exact ERIs).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum DensityFittingMode {
    /// Coulomb fitting only (`RI-J`), for pure DFT functionals.
    RiJ,
    /// Coulomb and exchange fitting (`RI-JK`), for RHF and global hybrid DFT.
    RiJk,
    /// Density-fitted MP2 correlation (`RI-MP2`, using `RI-JK` or conventional SCF).
    RiMp2,
}

/// Parsed computational method family.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum CalculationMethod {
    Rhf,
    Uhf,
    Rohf,
    Dft {
        functional: XcFunctional,
        unrestricted: bool,
    },
    Mp2,
    Ump2,
    Ccsd {
        triples: bool,
        unrestricted: bool,
    },
    Casscf {
        n_electrons: usize,
        n_orbitals: usize,
    },
    Cis {
        n_states: usize,
    },
    Tddft {
        functional: XcFunctional,
        tda: bool,
        n_states: usize,
    },
}

/// Parsed job type.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum JobKind {
    SinglePoint,
    Force,
    Opt {
        tight: OptThresholdPreset,
    },
    TsOpt {
        tight: OptThresholdPreset,
        qst2: bool,
        qst3: bool,
    },
    Freq {
        symmetry_number: usize,
    },
    OptFreq {
        tight: OptThresholdPreset,
        symmetry_number: usize,
    },
    Scan {
        mode: ScanMode,
    },
    Irc {
        direction: IrcDirection,
        max_points: usize,
        step_size_mbohr: usize,
    },
}

/// Complete validated Gaussian-style job deck (single step).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ParsedJobDeck {
    pub link0: Link0Directives,
    pub verbosity: OutputVerbosity,
    pub route_line: String,
    pub method: CalculationMethod,
    pub basis_name: String,
    pub basis_convention: Option<BasisConvention>,
    pub job_kind: JobKind,
    pub scf_config: RhfConfig,
    pub dft_grid: GridLevel,
    #[serde(default)]
    pub dft_grid_explicit: bool,
    #[serde(default)]
    pub df_mode: Option<DensityFittingMode>,
    #[serde(default)]
    pub aux_basis: Option<String>,
    #[serde(default)]
    pub libxc_spec: Option<String>,
    #[serde(default)]
    pub symmetry_mode: Option<String>,
    #[serde(default)]
    pub symm_symmetrize: bool,
    #[serde(default)]
    pub symm_reorient: bool,
    pub empirical_dispersion_d3bj: bool,
    #[serde(default)]
    pub dispersion_scheme: Option<String>,
    pub pcm: Option<PcmConfig>,
    pub mix_homo_lumo: bool,
    pub print_population: bool,
    pub nmr: bool,
    #[serde(default)]
    pub nmr_giao_requested: bool,
    #[serde(default)]
    pub nmr_reference: Option<String>,
    pub esp_charges: Option<EspChargeKind>,
    pub nbo: bool,
    pub raman: bool,
    pub anharmonic: bool,
    pub opt_algorithm: OptAlgorithm,
    pub geom_from_checkpoint: bool,
    pub title: String,
    pub molecule: Molecule,
    pub secondary_molecules: Vec<Molecule>,
    pub mod_redundant: Vec<ModRedundantSpec>,
    pub custom_basis_section: Option<String>,
}

/// Central registry of methods and options that have not yet been validated against external references.
pub const EXPERIMENTAL_METHODS: &[&str] = &[
    "SMD",
    "Anharmonic",
    "Raman",
    "IRC",
    "QST2/QST3",
    "ECP/GenECP",
    "NBO-style population analysis",
];

/// Return the subset of [`EXPERIMENTAL_METHODS`] active in `deck`.
#[must_use]
pub fn detect_experimental_features(deck: &ParsedJobDeck) -> Vec<&'static str> {
    let mut out = Vec::new();
    let _ = &deck.method;
    if deck
        .pcm
        .as_ref()
        .is_some_and(|p| matches!(p.kind, PcmKind::Smd))
    {
        out.push("SMD");
    }
    if deck.anharmonic {
        out.push("Anharmonic");
    }
    if deck.raman {
        out.push("Raman");
    }
    if matches!(deck.job_kind, JobKind::Irc { .. }) {
        out.push("IRC");
    }
    if matches!(
        deck.job_kind,
        JobKind::TsOpt { qst2: true, .. } | JobKind::TsOpt { qst3: true, .. }
    ) {
        out.push("QST2/QST3");
    }
    let basis_low = deck.basis_name.to_ascii_lowercase();
    let has_custom_ecp = deck
        .custom_basis_section
        .as_deref()
        .is_some_and(|s| s.to_ascii_lowercase().contains("ecp"));
    if basis_low.contains("lanl2dz")
        || basis_low.contains("genecp")
        || basis_low == "sdd"
        || has_custom_ecp
    {
        out.push("ECP/GenECP");
    }
    if deck.nbo {
        out.push("NBO-style population analysis");
    }
    if matches!(
        deck.method,
        CalculationMethod::Dft {
            functional: XcFunctional::Wb97xd,
            ..
        }
    ) {
        out.push(
            "wB97X-D: exchange-correlation part only; the empirical dispersion term is NOT included",
        );
    }
    out
}

/// Format the standard `EXPERIMENTAL:` banner line for log headers and UI badges when applicable.
#[must_use]
pub fn format_experimental_banner(deck: &ParsedJobDeck) -> Option<String> {
    let feats = detect_experimental_features(deck);
    if feats.is_empty() {
        None
    } else {
        Some(format!(
            "EXPERIMENTAL: {} not yet validated against external references",
            feats.join(", ")
        ))
    }
}

/// Parse a Gaussian-style multi-step (`--Link1--`) `.gjf` / `.com` input string into sequential [`ParsedJobDeck`] steps.
pub fn parse_multi_step_gjf(input: &str) -> Result<Vec<ParsedJobDeck>> {
    let mut chunks: Vec<String> = Vec::new();
    let mut cur = String::new();
    for line in input.lines() {
        if line.trim().eq_ignore_ascii_case("--Link1--") {
            if !cur.trim().is_empty() {
                chunks.push(std::mem::take(&mut cur));
            }
        } else {
            cur.push_str(line);
            cur.push('\n');
        }
    }
    if !cur.trim().is_empty() {
        chunks.push(cur);
    }
    if chunks.is_empty() {
        return Err(EngineError::UnsupportedFeature("empty input deck".into()));
    }
    let mut steps = Vec::with_capacity(chunks.len());
    for (step_idx, chunk) in chunks.iter().enumerate() {
        let prev_mol = steps.last().map(|s: &ParsedJobDeck| &s.molecule);
        let prev_basis = steps.last().map(|s: &ParsedJobDeck| s.basis_name.as_str());
        steps.push(parse_gjf_single_step(
            chunk, step_idx, prev_mol, prev_basis,
        )?);
    }
    Ok(steps)
}

/// Parse a Gaussian-style `.gjf` / `.com` input string into a validated [`ParsedJobDeck`] (Step 1).
///
/// Fails fast on unsupported Link 0 commands, unsupported route keywords, or invalid spin/geometry.
pub fn parse_gjf(input: &str) -> Result<ParsedJobDeck> {
    parse_gjf_single_step(input, 0, None, None)
}

fn parse_gjf_single_step(
    input: &str,
    step_idx: usize,
    prev_molecule: Option<&Molecule>,
    prev_basis: Option<&str>,
) -> Result<ParsedJobDeck> {
    let lines: Vec<&str> = input.lines().collect();
    let mut idx = 0usize;

    // 1. Link 0 directives (%)
    let mut link0 = Link0Directives::default();
    while idx < lines.len() {
        let trimmed = lines[idx].trim();
        if trimmed.is_empty() || trimmed.starts_with('!') {
            idx += 1;
            continue;
        }
        if !trimmed.starts_with('%') {
            break;
        }
        parse_link0_line(trimmed, &mut link0)?;
        idx += 1;
    }

    // 2. Route section (# ... until blank line)
    let mut route_parts = Vec::new();
    let mut verbosity = OutputVerbosity::Normal;
    while idx < lines.len() {
        let trimmed = lines[idx].trim();
        if trimmed.starts_with('!') {
            idx += 1;
            continue;
        }
        if trimmed.is_empty() {
            if !route_parts.is_empty() {
                idx += 1;
                break;
            }
            idx += 1;
            continue;
        }
        if route_parts.is_empty() {
            if !trimmed.starts_with('#') {
                return Err(EngineError::InvalidGeometry(format!(
                    "expected route line starting with '#', got '{trimmed}'"
                )));
            }
            let after_hash = trimmed.trim_start_matches('#');
            let first = after_hash.chars().next();
            let rest = match first {
                Some('p' | 'P') => {
                    verbosity = OutputVerbosity::Printed;
                    &after_hash[1..]
                }
                Some('t' | 'T') => {
                    verbosity = OutputVerbosity::Terse;
                    &after_hash[1..]
                }
                Some('n' | 'N') => {
                    verbosity = OutputVerbosity::Normal;
                    &after_hash[1..]
                }
                _ => after_hash,
            };
            route_parts.push(rest.trim().to_string());
        } else {
            route_parts.push(trimmed.to_string());
        }
        idx += 1;
    }

    if route_parts.is_empty() {
        return Err(EngineError::UnsupportedFeature(
            "missing route section (# ...)".into(),
        ));
    }
    let route_line = route_parts.join(" ");
    let mut route = parse_route_tokens(&route_line)?;
    if route.basis_name.eq_ignore_ascii_case("chkbas")
        && let Some(pb) = prev_basis
    {
        route.basis_name = pb.to_string();
    }

    // 3. Title section (until blank line) — optional when Geom=AllCheck
    let mut title_lines = Vec::new();
    while idx < lines.len() {
        let trimmed = lines[idx].trim();
        idx += 1;
        if trimmed.is_empty() {
            break;
        }
        title_lines.push(trimmed);
    }
    let title = if title_lines.is_empty() {
        if step_idx > 0 {
            format!("OpenQC Step {}", step_idx + 1)
        } else {
            "OpenQC Job".to_string()
        }
    } else {
        title_lines.join(" ")
    };

    let mut secondary_molecules = Vec::new();
    let mut mod_redundant = Vec::new();
    let mut custom_basis_section: Option<String> = None;

    let molecule = if route.geom_from_checkpoint {
        if let Some(prev) = prev_molecule {
            let mut m = prev.clone();
            m.name = title.clone();
            m
        } else {
            return Err(EngineError::UnsupportedFeature(
                "Geom=Check/AllCheck requires a preceding --Link1-- step or checkpoint".into(),
            ));
        }
    } else {
        // 4. Charge and multiplicity + coordinates block (Cartesian or Z-Matrix)
        let mol1 =
            parse_geometry_block(&lines, &mut idx, &title, route.coord_bohr, route.angles_rad)?;

        // Additional QST2 / QST3 geometries (title + blank + charge/mult + coords)
        let extra_geom_count = match route.job_kind {
            JobKind::TsOpt { qst3: true, .. } => 2,
            JobKind::TsOpt { qst2: true, .. } => 1,
            _ => 0,
        };
        for g_idx in 0..extra_geom_count {
            while idx < lines.len() && lines[idx].trim().is_empty() {
                idx += 1;
            }
            let mut sub_title = Vec::new();
            while idx < lines.len() {
                let t = lines[idx].trim();
                idx += 1;
                if t.is_empty() {
                    break;
                }
                sub_title.push(t);
            }
            let sub_name = if sub_title.is_empty() {
                format!("{title}_geom_{}", g_idx + 2)
            } else {
                sub_title.join(" ")
            };
            secondary_molecules.push(parse_geometry_block(
                &lines,
                &mut idx,
                &sub_name,
                route.coord_bohr,
                route.angles_rad,
            )?);
        }

        // Trailing sections: ModRedundant / Scan coordinates, Connectivity, and/or Gen / GenECP basis block
        let need_modred = route.has_mod_redundant || matches!(route.job_kind, JobKind::Scan { .. });
        let need_gen = matches!(
            route.basis_name.trim().to_ascii_lowercase().as_str(),
            "gen" | "genecp" | "gen_ecp"
        );

        let mut remaining_blocks: Vec<String> = Vec::new();
        while idx < lines.len() {
            while idx < lines.len() && lines[idx].trim().is_empty() {
                idx += 1;
            }
            if idx >= lines.len() {
                break;
            }
            if lines[idx].trim().eq_ignore_ascii_case("--Link1--") {
                return Err(EngineError::UnsupportedFeature(
                    "multi-step --Link1-- deck passed to single-step parse_gjf; use parse_multi_step_gjf".into(),
                ));
            }
            let mut blk = Vec::new();
            while idx < lines.len() {
                let trimmed = lines[idx].trim();
                if trimmed.eq_ignore_ascii_case("--Link1--") {
                    return Err(EngineError::UnsupportedFeature(
                        "multi-step --Link1-- deck passed to single-step parse_gjf; use parse_multi_step_gjf".into(),
                    ));
                }
                idx += 1;
                if trimmed.is_empty() && !need_gen {
                    break;
                }
                blk.push(trimmed.to_string());
            }
            if !blk.is_empty() {
                remaining_blocks.push(blk.join("\n"));
            }
        }

        // Strip trailing Geom=Connectivity blocks (lines starting with an integer atom index)
        remaining_blocks.retain(|blk| {
            let is_conn = blk.lines().all(|l| {
                let t = l.trim();
                t.is_empty()
                    || t.split_whitespace()
                        .next()
                        .is_some_and(|tok| tok.parse::<usize>().is_ok())
            });
            !is_conn
        });

        if need_modred && !remaining_blocks.is_empty() {
            let first = &remaining_blocks[0];
            let looks_mod = first.lines().any(|l| {
                let c = l.trim().chars().next().map(|ch| ch.to_ascii_uppercase());
                matches!(c, Some('B' | 'A' | 'D' | 'X'))
            });
            if looks_mod {
                let blk_str = remaining_blocks.remove(0);
                mod_redundant = parse_mod_redundant_block(&blk_str, mol1.atoms.len())?;
            }
        }
        if need_gen && !remaining_blocks.is_empty() {
            custom_basis_section = Some(remaining_blocks.join("\n\n"));
        }

        mol1
    };

    let mult = molecule.multiplicity.0;
    // Standard Gaussian/PySCF behavior: bare `HF` defaults to UHF when multiplicity > 1
    let resolved_method = match (route.explicit_rhf, route.method) {
        (true, CalculationMethod::Rhf) => CalculationMethod::Rhf,
        (false, CalculationMethod::Rhf) if mult > 1 => CalculationMethod::Uhf,
        (
            false,
            CalculationMethod::Dft {
                functional,
                unrestricted: false,
            },
        ) if mult > 1 => CalculationMethod::Dft {
            functional,
            unrestricted: true,
        },
        (_, CalculationMethod::Mp2) if mult > 1 => CalculationMethod::Ump2,
        (
            _,
            CalculationMethod::Ccsd {
                triples,
                unrestricted: false,
            },
        ) if mult > 1 => CalculationMethod::Ccsd {
            triples,
            unrestricted: true,
        },
        (_, CalculationMethod::Cis { .. }) if mult > 1 => {
            return Err(EngineError::UnsupportedFeature(
                "open-shell UCIS is not supported yet; use closed-shell singlet CIS".into(),
            ));
        }
        (_, CalculationMethod::Tddft { .. }) if mult > 1 => {
            return Err(EngineError::UnsupportedFeature(
                "open-shell UTDDFT is not supported yet; use closed-shell singlet TD-DFT".into(),
            ));
        }
        (_, m) => m,
    };

    Ok(ParsedJobDeck {
        link0,
        verbosity,
        route_line,
        method: resolved_method,
        basis_name: route.basis_name,
        basis_convention: route.basis_convention,
        job_kind: route.job_kind,
        scf_config: route.scf_config,
        dft_grid: route.dft_grid,
        dft_grid_explicit: route.dft_grid_explicit,
        df_mode: route.df_mode,
        aux_basis: route.aux_basis,
        libxc_spec: route.libxc_spec,
        symmetry_mode: route.symmetry_mode,
        symm_symmetrize: route.symm_symmetrize,
        symm_reorient: route.symm_reorient,
        empirical_dispersion_d3bj: route.empirical_dispersion_d3bj,
        dispersion_scheme: route.dispersion_scheme,
        pcm: route.pcm,
        mix_homo_lumo: route.mix_homo_lumo,
        print_population: route.print_population,
        nmr: route.nmr,
        nmr_giao_requested: route.nmr_giao_requested,
        nmr_reference: route.nmr_reference,
        esp_charges: route.esp_charges,
        nbo: route.nbo,
        raman: route.raman,
        anharmonic: route.anharmonic,
        opt_algorithm: route.opt_algorithm,
        geom_from_checkpoint: route.geom_from_checkpoint,
        title,
        molecule,
        secondary_molecules,
        mod_redundant,
        custom_basis_section,
    })
}

fn parse_element_token(tok: &str) -> Result<Option<Element>> {
    let base_raw = tok.split(['(', '-', '=']).next().unwrap_or(tok).trim();
    if let Ok(z) = base_raw.parse::<u8>() {
        if z == 0 {
            return Ok(None);
        }
        return Element::from_atomic_number(z).map(Some);
    }
    let base = base_raw.trim_end_matches(|c: char| c.is_ascii_digit());
    if base.eq_ignore_ascii_case("X")
        || base.eq_ignore_ascii_case("Xx")
        || base.eq_ignore_ascii_case("Bq")
        || base.eq_ignore_ascii_case("Tv")
    {
        return Ok(None);
    }
    Element::from_symbol(base).map(Some)
}

fn parse_geometry_block(
    lines: &[&str],
    idx: &mut usize,
    title: &str,
    coord_bohr: bool,
    angles_rad: bool,
) -> Result<Molecule> {
    while *idx < lines.len() && lines[*idx].trim().is_empty() {
        *idx += 1;
    }
    let cm_line = lines.get(*idx).map(|s| s.trim()).ok_or_else(|| {
        EngineError::InvalidGeometry("missing charge and spin multiplicity line".into())
    })?;
    *idx += 1;
    let cm_parts: Vec<&str> = cm_line
        .split(|c: char| c.is_whitespace() || c == ',')
        .filter(|s| !s.is_empty())
        .collect();
    if cm_parts.len() < 2 {
        return Err(EngineError::InvalidGeometry(format!(
            "expected '<charge> <multiplicity>', got '{cm_line}'"
        )));
    }
    let charge: i32 = cm_parts[0]
        .parse()
        .map_err(|_| EngineError::InvalidGeometry(format!("invalid charge '{}'", cm_parts[0])))?;
    let mult: u16 = cm_parts[1].parse().map_err(|_| {
        EngineError::InvalidGeometry(format!("invalid multiplicity '{}'", cm_parts[1]))
    })?;

    let mut raw_geom_lines: Vec<&str> = Vec::new();
    while *idx < lines.len() {
        let trimmed = lines[*idx].trim();
        if trimmed.is_empty() {
            *idx += 1;
            break;
        }
        let tl = trimmed.to_ascii_lowercase();
        if tl.starts_with("variables:") || tl.starts_with("constants:") {
            // Stop before consuming Variables:/Constants: header so Z-matrix var reader handles it
            break;
        }
        *idx += 1;
        raw_geom_lines.push(trimmed);
    }
    if raw_geom_lines.is_empty() {
        return Err(EngineError::InvalidGeometry(
            "empty molecule specification block".into(),
        ));
    }

    // Detect if this is a Cartesian block or a Z-Matrix block:
    // Cartesian lines have >= 4 tokens and tokens 1, 2, 3 (or 2, 3, 4 if freeze flag) are floats.
    let first_parts: Vec<&str> = raw_geom_lines[0]
        .split(|c: char| c.is_whitespace() || c == ',')
        .filter(|s| !s.is_empty())
        .collect();
    let is_cartesian = first_parts.len() >= 4
        && ((first_parts[1].parse::<f64>().is_ok()
            && first_parts[2].parse::<f64>().is_ok()
            && first_parts[3].parse::<f64>().is_ok())
            || (first_parts.len() >= 5
                && first_parts[1].parse::<i32>().is_ok()
                && first_parts[2].parse::<f64>().is_ok()
                && first_parts[3].parse::<f64>().is_ok()
                && first_parts[4].parse::<f64>().is_ok()));

    if is_cartesian {
        let scale = if coord_bohr {
            1.0 / ANGSTROM_TO_BOHR
        } else {
            1.0
        };
        let mut atoms = Vec::with_capacity(raw_geom_lines.len());
        for trimmed in raw_geom_lines {
            let parts: Vec<&str> = trimmed
                .split(|c: char| c.is_whitespace() || c == ',')
                .filter(|s| !s.is_empty())
                .collect();
            if parts[0].eq_ignore_ascii_case("Tv") {
                return Err(EngineError::UnsupportedFeature(
                    "periodic boundary condition (Tv) translation vectors are not supported yet"
                        .into(),
                ));
            }
            if parts.len() < 4 {
                return Err(EngineError::InvalidGeometry(format!(
                    "expected Cartesian coordinate line '<Element> <x> <y> <z>', got '{trimmed}'"
                )));
            }
            let Some(element) = parse_element_token(parts[0])? else {
                continue;
            };
            let (x_str, y_str, z_str, frozen) =
                if parts.len() >= 5 && parts[1].parse::<i32>().is_ok() {
                    (parts[2], parts[3], parts[4], parts[1].trim() == "-1")
                } else {
                    (parts[1], parts[2], parts[3], false)
                };
            let x: f64 = x_str
                .parse()
                .map_err(|_| EngineError::InvalidGeometry(format!("bad x coordinate '{x_str}'")))?;
            let y: f64 = y_str
                .parse()
                .map_err(|_| EngineError::InvalidGeometry(format!("bad y coordinate '{y_str}'")))?;
            let z: f64 = z_str
                .parse()
                .map_err(|_| EngineError::InvalidGeometry(format!("bad z coordinate '{z_str}'")))?;
            let mut atom = Atom::from_angstrom(element, [x * scale, y * scale, z * scale]);
            atom.frozen = frozen;
            atoms.push(atom);
        }
        return Molecule::new(
            title.to_string(),
            atoms,
            Charge(charge),
            SpinMultiplicity(mult),
        );
    }

    // Z-Matrix path: check if symbolic Variables:/Constants: follow after the blank line
    let mut vars: std::collections::HashMap<String, f64> = std::collections::HashMap::new();
    let needs_vars = raw_geom_lines.iter().any(|l| {
        let p: Vec<&str> = l
            .split(|c: char| c.is_whitespace() || c == ',')
            .filter(|s| !s.is_empty())
            .collect();
        [2, 4, 6]
            .into_iter()
            .any(|pos| p.get(pos).is_some_and(|tok| tok.parse::<f64>().is_err()))
    });
    if needs_vars {
        // Consume one or more variable/constant blocks
        while *idx < lines.len() {
            while *idx < lines.len() && lines[*idx].trim().is_empty() {
                *idx += 1;
            }
            if *idx >= lines.len() {
                break;
            }
            let peek = lines[*idx].trim();
            if peek.eq_ignore_ascii_case("--Link1--") {
                break;
            }
            let low = peek.to_ascii_lowercase();
            let is_var_header = low.starts_with("variables:") || low.starts_with("constants:");
            let is_var_assign = {
                let toks: Vec<&str> = peek
                    .split(|c: char| c.is_whitespace() || c == '=')
                    .filter(|s| !s.is_empty())
                    .collect();
                toks.len() >= 2
                    && toks[0].chars().next().is_some_and(|c| c.is_alphabetic())
                    && toks[1].parse::<f64>().is_ok()
            };
            if !is_var_header && !is_var_assign {
                break;
            }
            while *idx < lines.len() {
                let t = lines[*idx].trim();
                *idx += 1;
                if t.is_empty() {
                    break;
                }
                let tl = t.to_ascii_lowercase();
                if tl.starts_with("variables:") || tl.starts_with("constants:") {
                    continue;
                }
                let toks: Vec<&str> = t
                    .split(|c: char| c.is_whitespace() || c == '=')
                    .filter(|s| !s.is_empty())
                    .collect();
                if toks.len() >= 2
                    && let Ok(val) = toks[1].parse::<f64>()
                {
                    vars.insert(toks[0].to_ascii_lowercase(), val);
                }
            }
        }
    }

    let atoms = zmatrix_to_cartesian(&raw_geom_lines, &vars, coord_bohr, angles_rad)?;
    Molecule::new(
        title.to_string(),
        atoms,
        Charge(charge),
        SpinMultiplicity(mult),
    )
}

fn eval_zmat_val(tok: &str, vars: &std::collections::HashMap<String, f64>) -> Result<f64> {
    let t = tok.trim();
    if let Ok(v) = t.parse::<f64>() {
        return Ok(v);
    }
    let (sign, name) = if let Some(rest) = t.strip_prefix('-') {
        (-1.0, rest.trim())
    } else if let Some(rest) = t.strip_prefix('+') {
        (1.0, rest.trim())
    } else {
        (1.0, t)
    };
    vars.get(&name.to_ascii_lowercase())
        .map(|&v| sign * v)
        .ok_or_else(|| EngineError::InvalidGeometry(format!("undefined Z-matrix variable '{tok}'")))
}

fn resolve_zmat_ref(
    tok: &str,
    labels: &std::collections::HashMap<String, usize>,
    line: &str,
) -> Result<usize> {
    if let Ok(idx1) = tok.parse::<usize>()
        && idx1 >= 1
    {
        return Ok(idx1 - 1);
    }
    labels
        .get(&tok.to_ascii_lowercase())
        .copied()
        .ok_or_else(|| {
            EngineError::InvalidGeometry(format!("bad Z-matrix atom ref '{tok}' in '{line}'"))
        })
}

fn zmatrix_to_cartesian(
    lines: &[&str],
    vars: &std::collections::HashMap<String, f64>,
    coord_bohr: bool,
    angles_rad: bool,
) -> Result<Vec<Atom>> {
    let dist_scale = if coord_bohr {
        1.0 / ANGSTROM_TO_BOHR
    } else {
        1.0
    };
    let mut coords: Vec<[f64; 3]> = Vec::with_capacity(lines.len());
    let mut elems: Vec<Option<Element>> = Vec::with_capacity(lines.len());
    let mut labels: std::collections::HashMap<String, usize> = std::collections::HashMap::new();

    let norm = |v: [f64; 3]| -> [f64; 3] {
        let len = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        if len < 1.0e-14 {
            [1.0, 0.0, 0.0]
        } else {
            [v[0] / len, v[1] / len, v[2] / len]
        }
    };
    let sub = |a: [f64; 3], b: [f64; 3]| -> [f64; 3] { [a[0] - b[0], a[1] - b[1], a[2] - b[2]] };
    let cross = |a: [f64; 3], b: [f64; 3]| -> [f64; 3] {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let dot = |a: [f64; 3], b: [f64; 3]| -> f64 { a[0] * b[0] + a[1] * b[1] + a[2] * b[2] };

    for (idx, line) in lines.iter().enumerate() {
        let parts: Vec<&str> = line
            .split(|c: char| c.is_whitespace() || c == ',')
            .filter(|s| !s.is_empty())
            .collect();
        if parts.is_empty() {
            continue;
        }
        let elem = parse_element_token(parts[0])?;
        labels.insert(parts[0].to_ascii_lowercase(), coords.len());
        let pos = if idx == 0 {
            [0.0, 0.0, 0.0]
        } else if idx == 1 {
            if parts.len() < 3 {
                return Err(EngineError::InvalidGeometry(format!(
                    "invalid Z-matrix line '{line}'"
                )));
            }
            let r = eval_zmat_val(parts[2], vars)? * dist_scale;
            [0.0, 0.0, r]
        } else if idx == 2 {
            if parts.len() < 5 {
                return Err(EngineError::InvalidGeometry(format!(
                    "invalid Z-matrix line '{line}'"
                )));
            }
            let i1 = resolve_zmat_ref(parts[1], &labels, line)?;
            let i2 = resolve_zmat_ref(parts[3], &labels, line)?;
            let r = eval_zmat_val(parts[2], vars)? * dist_scale;
            let a_raw = eval_zmat_val(parts[4], vars)?;
            let theta = if angles_rad {
                a_raw
            } else {
                a_raw.to_radians()
            };
            let p1 = coords[i1];
            let p2 = coords[i2];
            let b_axis = norm(sub(p2, p1));
            let perp = if b_axis[0].abs() < 0.9 {
                norm(cross(b_axis, [1.0, 0.0, 0.0]))
            } else {
                norm(cross(b_axis, [0.0, 1.0, 0.0]))
            };
            [
                p1[0] + r * (theta.cos() * b_axis[0] + theta.sin() * perp[0]),
                p1[1] + r * (theta.cos() * b_axis[1] + theta.sin() * perp[1]),
                p1[2] + r * (theta.cos() * b_axis[2] + theta.sin() * perp[2]),
            ]
        } else {
            if parts.len() < 7 {
                return Err(EngineError::InvalidGeometry(format!(
                    "invalid Z-matrix line '{line}'"
                )));
            }
            let i1 = resolve_zmat_ref(parts[1], &labels, line)?;
            let i2 = resolve_zmat_ref(parts[3], &labels, line)?;
            let i3 = resolve_zmat_ref(parts[5], &labels, line)?;
            let r = eval_zmat_val(parts[2], vars)? * dist_scale;
            let a_raw = eval_zmat_val(parts[4], vars)?;
            let d_raw = eval_zmat_val(parts[6], vars)?;
            let fmt: i32 = parts
                .get(7)
                .and_then(|s| s.parse::<i32>().ok())
                .unwrap_or(0);
            let theta = if angles_rad {
                a_raw
            } else {
                a_raw.to_radians()
            };
            let p1 = coords[i1];
            let p2 = coords[i2];
            let p3 = coords[i3];

            if fmt == 1 || fmt == -1 {
                // Gaussian two-angle Z-matrix format: angle1 = (p2-p1, u), angle2 = (p3-p1, u)
                let a2 = if angles_rad {
                    d_raw
                } else {
                    d_raw.to_radians()
                };
                let u1 = norm(sub(p2, p1));
                let u2 = norm(sub(p3, p1));
                let c12 = dot(u1, u2).clamp(-0.99999999, 0.99999999);
                let c1 = theta.cos();
                let c2 = a2.cos();
                let denom = (1.0 - c12 * c12).max(1.0e-12);
                let alpha = (c1 - c12 * c2) / denom;
                let beta = (c2 - c12 * c1) / denom;
                let in_plane = [
                    alpha * u1[0] + beta * u2[0],
                    alpha * u1[1] + beta * u2[1],
                    alpha * u1[2] + beta * u2[2],
                ];
                let sq_rem = (1.0 - dot(in_plane, in_plane)).max(0.0).sqrt();
                let n_raw = cross(u1, u2);
                let n_vec = if dot(n_raw, n_raw) < 1.0e-18 {
                    if u1[0].abs() < 0.9 {
                        norm(cross([1.0, 0.0, 0.0], u1))
                    } else {
                        norm(cross([0.0, 1.0, 0.0], u1))
                    }
                } else {
                    norm(n_raw)
                };
                let sgn = if fmt == 1 { 1.0 } else { -1.0 };
                let dir = [
                    in_plane[0] + sgn * sq_rem * n_vec[0],
                    in_plane[1] + sgn * sq_rem * n_vec[1],
                    in_plane[2] + sgn * sq_rem * n_vec[2],
                ];
                [p1[0] + r * dir[0], p1[1] + r * dir[1], p1[2] + r * dir[2]]
            } else {
                let phi = if angles_rad {
                    d_raw
                } else {
                    d_raw.to_radians()
                };
                let bc = norm(sub(p1, p2));
                let ab = sub(p2, p3);
                let n_raw = cross(ab, bc);
                let n_vec = if dot(n_raw, n_raw) < 1.0e-18 {
                    if bc[0].abs() < 0.9 {
                        norm(cross([1.0, 0.0, 0.0], bc))
                    } else {
                        norm(cross([0.0, 1.0, 0.0], bc))
                    }
                } else {
                    norm(n_raw)
                };
                let m_vec = cross(n_vec, bc);
                let sin_t = theta.sin();
                let cos_t = theta.cos();
                let dir = [
                    -bc[0] * cos_t
                        + m_vec[0] * (sin_t * phi.cos())
                        + n_vec[0] * (sin_t * phi.sin()),
                    -bc[1] * cos_t
                        + m_vec[1] * (sin_t * phi.cos())
                        + n_vec[1] * (sin_t * phi.sin()),
                    -bc[2] * cos_t
                        + m_vec[2] * (sin_t * phi.cos())
                        + n_vec[2] * (sin_t * phi.sin()),
                ];
                [p1[0] + r * dir[0], p1[1] + r * dir[1], p1[2] + r * dir[2]]
            }
        };
        elems.push(elem);
        coords.push(pos);
    }

    let mut atoms = Vec::with_capacity(elems.len());
    for (el, xyz) in elems.into_iter().zip(coords) {
        if let Some(element) = el {
            atoms.push(Atom::from_angstrom(element, xyz));
        }
    }
    Ok(atoms)
}

fn parse_mod_redundant_block(block: &str, n_atoms: usize) -> Result<Vec<ModRedundantSpec>> {
    let mut specs = Vec::new();
    for raw_line in block.lines() {
        let line = raw_line.trim();
        if line.is_empty() || line.starts_with('!') {
            continue;
        }
        let toks: Vec<&str> = line.split_whitespace().collect();
        let kind = toks[0].to_ascii_uppercase();
        let parse_atom_idx = |s: &str| -> Result<usize> {
            let one_based: usize = s.parse().map_err(|_| {
                EngineError::InvalidGeometry(format!("invalid ModRedundant atom index '{s}'"))
            })?;
            if one_based == 0 || one_based > n_atoms {
                return Err(EngineError::InvalidGeometry(format!(
                    "ModRedundant atom index {one_based} out of 1..={n_atoms}"
                )));
            }
            Ok(one_based - 1)
        };
        let (primitive, action_pos) = match kind.as_str() {
            "B" | "R" => {
                if toks.len() < 3 {
                    return Err(EngineError::InvalidGeometry(format!(
                        "bad ModRedundant bond: {line}"
                    )));
                }
                (
                    InternalPrimitive::Bond(parse_atom_idx(toks[1])?, parse_atom_idx(toks[2])?),
                    3,
                )
            }
            "A" => {
                if toks.len() < 4 {
                    return Err(EngineError::InvalidGeometry(format!(
                        "bad ModRedundant angle: {line}"
                    )));
                }
                (
                    InternalPrimitive::Angle(
                        parse_atom_idx(toks[1])?,
                        parse_atom_idx(toks[2])?,
                        parse_atom_idx(toks[3])?,
                    ),
                    4,
                )
            }
            "D" => {
                if toks.len() < 5 {
                    return Err(EngineError::InvalidGeometry(format!(
                        "bad ModRedundant dihedral: {line}"
                    )));
                }
                (
                    InternalPrimitive::Dihedral(
                        parse_atom_idx(toks[1])?,
                        parse_atom_idx(toks[2])?,
                        parse_atom_idx(toks[3])?,
                        parse_atom_idx(toks[4])?,
                    ),
                    5,
                )
            }
            _ => {
                return Err(EngineError::UnsupportedFeature(format!(
                    "unsupported ModRedundant coordinate type '{}'",
                    toks[0]
                )));
            }
        };

        let act_tok = toks
            .get(action_pos)
            .map(|s| s.to_ascii_uppercase())
            .unwrap_or_else(|| "B".to_string());
        let action = match act_tok.as_str() {
            "B" => ModRedundantAction::Build,
            "F" => ModRedundantAction::Freeze,
            "K" => ModRedundantAction::Kill,
            "S" => {
                let n_steps: usize = toks
                    .get(action_pos + 1)
                    .and_then(|s| s.parse().ok())
                    .ok_or_else(|| {
                        EngineError::InvalidGeometry(format!(
                            "ModRedundant Scan requires '<n_steps> <step_size>' on line '{line}'"
                        ))
                    })?;
                let raw_step: f64 = toks
                    .get(action_pos + 2)
                    .and_then(|s| s.parse().ok())
                    .ok_or_else(|| {
                        EngineError::InvalidGeometry(format!(
                            "ModRedundant Scan requires '<n_steps> <step_size>' on line '{line}'"
                        ))
                    })?;
                let step_size_au = if primitive.is_angle_like() {
                    raw_step.to_radians()
                } else {
                    raw_step * ANGSTROM_TO_BOHR
                };
                ModRedundantAction::Scan {
                    n_steps,
                    step_size_au,
                }
            }
            other => {
                return Err(EngineError::UnsupportedFeature(format!(
                    "unsupported ModRedundant action '{other}' (expected B, F, K, or S)"
                )));
            }
        };
        specs.push(ModRedundantSpec { primitive, action });
    }
    Ok(specs)
}

fn parse_link0_line(line: &str, link0: &mut Link0Directives) -> Result<()> {
    let body = &line[1..];
    let (key_raw, val) = match body.split_once('=') {
        Some((k, v)) => (k.trim().to_ascii_lowercase(), Some(v.trim().to_string())),
        None => (
            body.split_whitespace()
                .next()
                .unwrap_or("")
                .trim()
                .to_ascii_lowercase(),
            None,
        ),
    };
    match key_raw.as_str() {
        "mem" => link0.memory_spec = val,
        "nprocshared" | "nproc" => {
            let n = val
                .as_deref()
                .and_then(|s| s.parse::<usize>().ok())
                .ok_or_else(|| {
                    EngineError::UnsupportedFeature(format!("invalid %NProcShared: {line}"))
                })?;
            link0.nproc_shared = Some(n);
        }
        "chk" => link0.chk_file = val,
        "oldchk" => link0.old_chk_file = val,
        "nosave" => link0.no_save = true,
        "rwf" | "int" | "d2e" | "kjob" | "nproclinda" | "subst" | "save" | "lindaworkers"
        | "gpu" => {
            // Accepted Link 0 runtime/scratch directives
        }
        _ => {
            return Err(EngineError::UnsupportedFeature(format!(
                "unrecognized Link 0 directive '{line}'"
            )));
        }
    }
    Ok(())
}

struct ParsedRoute {
    method: CalculationMethod,
    explicit_rhf: bool,
    basis_name: String,
    basis_convention: Option<BasisConvention>,
    job_kind: JobKind,
    scf_config: RhfConfig,
    dft_grid: GridLevel,
    dft_grid_explicit: bool,
    df_mode: Option<DensityFittingMode>,
    aux_basis: Option<String>,
    libxc_spec: Option<String>,
    symmetry_mode: Option<String>,
    symm_symmetrize: bool,
    symm_reorient: bool,
    empirical_dispersion_d3bj: bool,
    dispersion_scheme: Option<String>,
    pcm: Option<PcmConfig>,
    mix_homo_lumo: bool,
    print_population: bool,
    nmr: bool,
    nmr_giao_requested: bool,
    nmr_reference: Option<String>,
    esp_charges: Option<EspChargeKind>,
    nbo: bool,
    raman: bool,
    anharmonic: bool,
    has_mod_redundant: bool,
    opt_algorithm: OptAlgorithm,
    geom_from_checkpoint: bool,
    coord_bohr: bool,
    angles_rad: bool,
}

fn is_standalone_basis_token(lower: &str) -> bool {
    matches!(
        lower,
        "sto-3g"
            | "sto3g"
            | "sto-3g*"
            | "3-21g"
            | "321g"
            | "4-31g"
            | "431g"
            | "6-31g"
            | "631g"
            | "6-31g*"
            | "6-31g**"
            | "6-31g(d)"
            | "6-31g(d,p)"
            | "6-31+g*"
            | "6-31+g(d)"
            | "6-31+g(d,p)"
            | "6-31++g(d,p)"
            | "6-311g"
            | "6-311g*"
            | "6-311g**"
            | "6-311g(d)"
            | "6-311g(d,p)"
            | "6-311+g(d,p)"
            | "6-311++g(d,p)"
            | "def2-svp"
            | "def2svp"
            | "lanl2dz"
            | "sdd"
            | "d95"
            | "d95v"
            | "cc-pvdz"
            | "aug-cc-pvdz"
            | "chkbas"
            | "gen"
            | "genecp"
            | "gen_ecp"
    )
}

fn parse_route_tokens(route: &str) -> Result<ParsedRoute> {
    let tokens = split_route_preserving_parens(route);
    let mut method: Option<(CalculationMethod, bool)> = None;
    let mut basis_name: Option<String> = None;
    let mut basis_convention: Option<BasisConvention> = None;
    let mut job_kind = JobKind::SinglePoint;
    let mut scf_config = RhfConfig::default();
    let mut explicit_scf_tol = false;
    let mut dft_grid = GridLevel::UltraFine;
    let mut dft_grid_explicit = false;
    let mut df_mode: Option<DensityFittingMode> = None;
    let mut aux_basis: Option<String> = None;
    let mut libxc_spec: Option<String> = None;
    let mut symmetry_mode: Option<String> = None;
    let mut symm_symmetrize = false;
    let mut symm_reorient = false;
    let mut empirical_dispersion_d3bj = false;
    let mut dispersion_scheme: Option<String> = None;
    let mut pcm: Option<PcmConfig> = None;
    let mut td_request: Option<(bool, usize)> = None;
    let mut mix_homo_lumo = false;
    let mut print_population = true;
    let mut nmr = false;
    let mut nmr_giao_requested = false;
    let mut nmr_reference: Option<String> = None;
    let mut esp_charges: Option<EspChargeKind> = None;
    let mut nbo = false;
    let mut raman = false;
    let mut anharmonic = false;
    let mut has_mod_redundant = false;
    let mut opt_algorithm = OptAlgorithm::TrustRadiusBfgs;
    let mut geom_from_checkpoint = false;
    let mut coord_bohr = false;
    let mut angles_rad = false;

    for token in tokens {
        // Method/Basis slash syntax ONLY when '/' is outside parentheses (so IOp(5/8=2) is not split!)
        let mut slash_outside = None;
        let mut p_depth = 0i32;
        for (byte_idx, ch) in token.char_indices() {
            match ch {
                '(' => p_depth += 1,
                ')' => p_depth = (p_depth - 1).max(0),
                '/' if p_depth == 0 => {
                    slash_outside = Some(byte_idx);
                    break;
                }
                _ => {}
            }
        }
        if let Some(s_idx) = slash_outside {
            let m_part = &token[..s_idx];
            let b_part = &token[s_idx + 1..];
            if !m_part.is_empty() {
                let m_low = m_part.to_ascii_lowercase();
                let (m_kw, m_opt) = split_keyword_option(&m_low);
                if m_kw == "ccsd(t)"
                    || m_kw == "uccsd(t)"
                    || m_kw == "rccsd(t)"
                    || m_low == "ccsd(t)"
                    || m_low == "uccsd(t)"
                    || m_low == "rccsd(t)"
                {
                    let unres = m_low.starts_with('u');
                    method = Some((
                        CalculationMethod::Ccsd {
                            triples: true,
                            unrestricted: unres,
                        },
                        !unres,
                    ));
                } else if m_kw == "cis" || m_kw == "rcis" || m_kw == "ucis" {
                    method = Some((parse_cis_method(m_opt.as_deref())?, true));
                } else if m_kw == "casscf" || m_kw == "cas" {
                    method = Some((parse_casscf_method(m_opt.as_deref())?, true));
                } else if m_kw == "gvb" {
                    let n_pairs = m_opt
                        .as_deref()
                        .and_then(|s| s.trim().parse::<usize>().ok())
                        .unwrap_or(0);
                    if n_pairs == 0 {
                        method = Some((CalculationMethod::Rohf, true));
                    } else {
                        return Err(EngineError::UnsupportedFeature(format!(
                            "GVB({n_pairs}) with >0 geminal pairs is not supported yet (GVB(0) maps to ROHF)"
                        )));
                    }
                } else {
                    let base_m = if m_kw == "mp2"
                        || m_kw == "rmp2"
                        || m_kw == "ump2"
                        || m_kw == "ccsd"
                        || m_kw == "rccsd"
                        || m_kw == "uccsd"
                    {
                        m_kw.as_str()
                    } else {
                        m_part
                    };
                    if let Some((parsed_m, expl_r, lx_spec, disp_opt)) =
                        try_parse_libxc_method(base_m)
                    {
                        method = Some((parsed_m, expl_r));
                        libxc_spec = Some(lx_spec);
                        if let Some(ds) = disp_opt {
                            empirical_dispersion_d3bj = ds.starts_with("d3");
                            dispersion_scheme = Some(ds.to_string());
                        }
                    } else {
                        let (parsed_m, expl_r, disp_opt) = parse_method_token_ext(base_m)?;
                        method = Some((parsed_m, expl_r));
                        if let Some(ds) = disp_opt {
                            empirical_dispersion_d3bj = ds.starts_with("d3");
                            dispersion_scheme = Some(ds.to_string());
                        }
                    }
                }
            }
            if !b_part.is_empty() {
                basis_name = Some(b_part.to_string());
            }
            continue;
        }

        let lower = token.to_ascii_lowercase();
        if is_standalone_basis_token(&lower) {
            basis_name = Some(token);
            continue;
        }
        if lower == "ccsd(t)" || lower == "uccsd(t)" || lower == "rccsd(t)" {
            let unres = lower.starts_with('u');
            method = Some((
                CalculationMethod::Ccsd {
                    triples: true,
                    unrestricted: unres,
                },
                !unres,
            ));
            continue;
        }

        let (kw, opt) = split_keyword_option(&lower);

        // Standalone `Scan` (without `/basis`) is always the Gaussian PES scan job keyword;
        // select the SCAN meta-GGA functional with `SCAN/<basis>` (e.g. `SCAN/def2-SVP`).
        if kw != "scan"
            && let Some((parsed_m, expl_r, lx_spec, disp_opt)) = try_parse_libxc_method(&token)
        {
            method = Some((parsed_m, expl_r));
            libxc_spec = Some(lx_spec);
            if let Some(ds) = disp_opt {
                empirical_dispersion_d3bj = ds.starts_with("d3");
                dispersion_scheme = Some(ds.to_string());
            }
            continue;
        }

        match kw.as_str() {
            "rhf" | "hf" | "uhf" | "rohf" | "mp2" | "rmp2" | "ump2" | "ccsd" | "rccsd"
            | "uccsd" | "svwn" | "svwn5" | "pbe" | "pbepbe" | "blyp" | "b3lyp" | "pbe0"
            | "pbe1pbe" | "tpss" | "tpsstpss" | "m062x" | "m06-2x" | "wb97xd" | "wb97x-d"
            | "rsvwn5" | "rpbe" | "rblyp" | "rb3lyp" | "rpbe0" | "rtpss" | "rm062x" | "rm06-2x"
            | "rwb97xd" | "usvwn5" | "upbe" | "ublyp" | "ub3lyp" | "upbe0" | "utpss" | "um062x"
            | "um06-2x" | "uwb97xd" | "b3lyp-d3" | "b3lyp-d3bj" | "pbe-d3" | "pbe-d3bj"
            | "blyp-d3" | "blyp-d3bj" | "pbe0-d3" | "pbe0-d3bj" | "tpss-d3" | "tpss-d3bj"
            | "b3lyp-d4" | "pbe-d4" | "blyp-d4" | "pbe0-d4" | "tpss-d4" | "wb97x-d4" => {
                let (parsed_m, expl_r, disp_opt) = parse_method_token_ext(&kw)?;
                method = Some((parsed_m, expl_r));
                if let Some(ds) = disp_opt {
                    empirical_dispersion_d3bj = ds.starts_with("d3");
                    dispersion_scheme = Some(ds.to_string());
                }
            }
            "cis" | "rcis" | "ucis" => method = Some((parse_cis_method(opt.as_deref())?, true)),
            "casscf" | "cas" => method = Some((parse_casscf_method(opt.as_deref())?, true)),
            "gvb" => {
                let n_pairs = opt
                    .as_deref()
                    .and_then(|s| s.trim().parse::<usize>().ok())
                    .unwrap_or(0);
                if n_pairs == 0 {
                    method = Some((CalculationMethod::Rohf, true));
                } else {
                    return Err(EngineError::UnsupportedFeature(format!(
                        "GVB({n_pairs}) with >0 geminal pairs is not supported yet (GVB(0) maps to ROHF)"
                    )));
                }
            }
            "td" | "tddft" => td_request = Some(parse_td_options(opt.as_deref(), false)?),
            "tda" => td_request = Some(parse_td_options(opt.as_deref(), true)?),
            "empiricaldispersion" => {
                if let Some(o) = opt.as_deref() {
                    let norm = o.to_ascii_lowercase().replace(' ', "");
                    match norm.as_str() {
                        "gd3bj" | "d3bj" => {
                            empirical_dispersion_d3bj = true;
                            dispersion_scheme = Some("d3bj".to_string());
                        }
                        "gd3" | "d3" | "d3zero" => {
                            empirical_dispersion_d3bj = true;
                            dispersion_scheme = Some("d3zero".to_string());
                        }
                        "gd3bj(atm)" | "d3bj(atm)" | "gd3bj-atm" => {
                            empirical_dispersion_d3bj = true;
                            dispersion_scheme = Some("d3bj-atm".to_string());
                        }
                        "gd3(atm)" | "d3(atm)" | "gd3-atm" => {
                            empirical_dispersion_d3bj = true;
                            dispersion_scheme = Some("d3zero-atm".to_string());
                        }
                        "d4" | "gd4" | "d4(atm)" | "gd4(atm)" | "d4-atm" => {
                            empirical_dispersion_d3bj = false;
                            dispersion_scheme = Some("d4".to_string());
                        }
                        "d4(2b)" | "gd4(2b)" | "d4-2b" => {
                            empirical_dispersion_d3bj = false;
                            dispersion_scheme = Some("d4-2b".to_string());
                        }
                        "d4s" | "gd4s" => {
                            empirical_dispersion_d3bj = false;
                            dispersion_scheme = Some("d4s".to_string());
                        }
                        "none" | "nodispersion" => {
                            empirical_dispersion_d3bj = false;
                            dispersion_scheme = None;
                        }
                        other => {
                            return Err(EngineError::UnsupportedFeature(format!(
                                "unknown EmpiricalDispersion option '{other}' (supported: GD3BJ, GD3, GD3BJ(ATM), GD3(ATM), D4, D4(2B), D4S, NoDispersion)"
                            )));
                        }
                    }
                } else {
                    empirical_dispersion_d3bj = true;
                    dispersion_scheme = Some("d3bj".to_string());
                }
            }
            "d3bj" => {
                empirical_dispersion_d3bj = true;
                dispersion_scheme = Some("d3bj".to_string());
            }
            "d3zero" => {
                empirical_dispersion_d3bj = true;
                dispersion_scheme = Some("d3zero".to_string());
            }
            "d4" => {
                empirical_dispersion_d3bj = false;
                dispersion_scheme = Some("d4".to_string());
            }
            "d4-2b" => {
                empirical_dispersion_d3bj = false;
                dispersion_scheme = Some("d4-2b".to_string());
            }
            "d4s" => {
                empirical_dispersion_d3bj = false;
                dispersion_scheme = Some("d4s".to_string());
            }
            "nodispersion" => {
                empirical_dispersion_d3bj = false;
                dispersion_scheme = None;
            }
            "rij" | "ri-j" | "df-j" => {
                df_mode = Some(DensityFittingMode::RiJ);
                if let Some(o) = opt.as_deref()
                    && !o.trim().is_empty()
                {
                    aux_basis = Some(o.trim().to_string());
                }
            }
            "rijk" | "ri-jk" | "df-jk" | "df" => {
                df_mode = Some(DensityFittingMode::RiJk);
                if let Some(o) = opt.as_deref()
                    && !o.trim().is_empty()
                {
                    aux_basis = Some(o.trim().to_string());
                }
            }
            "rimp2" | "ri-mp2" | "df-mp2" => {
                df_mode = Some(DensityFittingMode::RiMp2);
                if let Some(o) = opt.as_deref()
                    && !o.trim().is_empty()
                {
                    aux_basis = Some(o.trim().to_string());
                }
            }
            "auxbasis" | "aux" | "autoaux" => {
                if let Some(o) = opt.as_deref()
                    && !o.trim().is_empty()
                {
                    aux_basis = Some(o.trim().to_string());
                }
                if df_mode.is_none() {
                    df_mode = Some(DensityFittingMode::RiJk);
                }
            }
            "scrf" => pcm = Some(parse_scrf_options(opt.as_deref())?),
            "sp" => job_kind = JobKind::SinglePoint,
            "force" => job_kind = JobKind::Force,
            "opt" => {
                let parsed_opt = parse_opt_options(opt.as_deref())?;
                opt_algorithm = parsed_opt.algorithm;
                has_mod_redundant |= parsed_opt.mod_redundant;
                if parsed_opt.ts || parsed_opt.qst2 || parsed_opt.qst3 {
                    job_kind = JobKind::TsOpt {
                        tight: parsed_opt.preset,
                        qst2: parsed_opt.qst2,
                        qst3: parsed_opt.qst3,
                    };
                } else {
                    job_kind = match job_kind {
                        JobKind::Freq { symmetry_number }
                        | JobKind::OptFreq {
                            symmetry_number, ..
                        } => JobKind::OptFreq {
                            tight: parsed_opt.preset,
                            symmetry_number,
                        },
                        _ => JobKind::Opt {
                            tight: parsed_opt.preset,
                        },
                    };
                }
            }
            "scan" => {
                let mode = parse_scan_options(opt.as_deref())?;
                has_mod_redundant = true;
                job_kind = JobKind::Scan { mode };
            }
            "irc" => {
                let (direction, max_points, step_size_mbohr) = parse_irc_options(opt.as_deref())?;
                job_kind = JobKind::Irc {
                    direction,
                    max_points,
                    step_size_mbohr,
                };
            }
            "freq" => {
                let (symmetry_number, req_raman, req_anharm) = parse_freq_options(opt.as_deref())?;
                raman |= req_raman;
                anharmonic |= req_anharm;
                job_kind = match job_kind {
                    JobKind::Opt { tight } | JobKind::OptFreq { tight, .. } => JobKind::OptFreq {
                        tight,
                        symmetry_number,
                    },
                    JobKind::TsOpt { .. } => {
                        return Err(EngineError::UnsupportedFeature(
                            "Opt=TS cannot be combined with Freq in a single route; run Freq in a follow-up --Link1-- step"
                                .into(),
                        ));
                    }
                    _ => JobKind::Freq { symmetry_number },
                };
            }
            "nmr" => {
                if let Some(o) = opt.as_deref() {
                    for part in o.split(',').map(str::trim).filter(|s| !s.is_empty()) {
                        match part {
                            "giao" => nmr_giao_requested = true,
                            "tms" | "reference=tms" | "ref=tms" => {
                                nmr_reference = Some("TMS".to_string());
                            }
                            "csgt" | "igaim" | "all" | "print" | "susceptibility" | "suscep"
                            | "spinspin" | "mixed" => {}
                            _ => {
                                return Err(EngineError::UnsupportedFeature(format!(
                                    "NMR option '{part}' is not supported (supported: GIAO, CSGT, Reference=TMS)"
                                )));
                            }
                        }
                    }
                }
                nmr = true;
            }
            "5d" | "7f" => basis_convention = Some(BasisConvention::Spherical),
            "6d" | "10f" => basis_convention = Some(BasisConvention::Cartesian),
            "nosymm" | "nosymmetry" | "nosym" => {
                symmetry_mode = Some("off".to_string());
            }
            "symm" | "symmetry" => {
                if let Some(o) = opt.as_deref() {
                    for part in o.split(',').map(str::trim).filter(|s| !s.is_empty()) {
                        match part {
                            "off" | "none" | "nosymm" | "nosym" => {
                                symmetry_mode = Some("off".to_string());
                            }
                            "loose" => symmetry_mode = Some("loose".to_string()),
                            "standard" | "std" | "on" => {
                                symmetry_mode = Some("standard".to_string());
                            }
                            "tight" | "verytight" => symmetry_mode = Some("tight".to_string()),
                            "symmetrize" => symm_symmetrize = true,
                            "reorient" => symm_reorient = true,
                            other => {
                                return Err(EngineError::UnsupportedFeature(format!(
                                    "unknown Symmetry option '{other}' (supported: Off, Loose, Standard, Tight, Reorient, Symmetrize)"
                                )));
                            }
                        }
                    }
                } else {
                    symmetry_mode = Some("standard".to_string());
                }
            }
            "test" | "complex" | "punch" | "trakio" | "fmm" | "polar" | "cphf" | "tran"
            | "density" | "output" | "iop" | "iop1" | "direct" | "incore" | "gfinput"
            | "gfprint" | "maxdisk" | "cachesize" | "pseudo" | "external" | "use" | "mdv"
            | "est" | "tight" | "verytight" | "loose" | "scfdm" | "raff" | "noraff"
            | "extrabasis" | "counterpoise" | "counter" | "sparse" => {}
            "vshift" => {
                if let Some(v_s) = opt.as_deref()
                    && let Ok(v) = v_s.parse::<f64>()
                {
                    scf_config.level_shift_ha = Some((v / 1000.0).max(0.0));
                }
            }
            "scfcon" => {
                if let Some(n_s) = opt.as_deref()
                    && let Ok(n) = n_s.parse::<i32>()
                {
                    scf_config.density_rms_tol = 10.0_f64.powi(-n);
                    scf_config.energy_tol = 10.0_f64.powi(-(n + 1).min(12));
                    explicit_scf_tol = true;
                }
            }
            "scfcyc" => {
                if let Some(n_s) = opt.as_deref()
                    && let Ok(n) = n_s.parse::<usize>()
                {
                    scf_config.max_cycles = n;
                }
            }
            "optcyc" => {}
            "units" => {
                if let Some(o) = opt.as_deref() {
                    for part in o.split(',').map(str::trim).filter(|s| !s.is_empty()) {
                        match part {
                            "bohr" | "au" => coord_bohr = true,
                            "ang" | "angstrom" => coord_bohr = false,
                            "rad" | "radian" | "radians" => angles_rad = true,
                            "deg" | "degree" | "degrees" => angles_rad = false,
                            _ => {}
                        }
                    }
                }
            }
            "geom" => {
                if let Some(o) = opt.as_deref() {
                    for part in o.split(',').map(str::trim).filter(|s| !s.is_empty()) {
                        match part {
                            "connectivity" | "coord" | "nocrowd" | "nocrowding"
                            | "printinputorient" | "newdefinition" | "distance" | "angle"
                            | "dihedral" => {}
                            "check" | "checkpoint" | "allcheck" => geom_from_checkpoint = true,
                            "modredundant" | "addredundant" => has_mod_redundant = true,
                            _ => {}
                        }
                    }
                }
            }
            "scf" => {
                if apply_scf_options(opt.as_deref(), &mut scf_config)? {
                    explicit_scf_tol = true;
                }
            }
            "int" | "integral" => {
                if let Some(o) = opt.as_deref() {
                    for part in o.split(',').map(str::trim).filter(|s| !s.is_empty()) {
                        if let Some(g) = part.strip_prefix("grid=") {
                            dft_grid = parse_grid_token(g)?;
                            dft_grid_explicit = true;
                        } else if matches!(
                            part,
                            "coarse"
                                | "medium"
                                | "fine"
                                | "finegrid"
                                | "ultrafine"
                                | "ultrafinegrid"
                        ) {
                            dft_grid = parse_grid_token(part)?;
                            dft_grid_explicit = true;
                        }
                    }
                }
            }
            "guess" => {
                if let Some(o) = opt.as_deref() {
                    for part in o.split(',').map(str::trim).filter(|s| !s.is_empty()) {
                        match part {
                            "sad" | "atom" | "harris" | "indo" | "huckel" => {
                                scf_config.guess = scf_core::InitialGuess::Sad
                            }
                            "core" | "hcore" => scf_config.guess = scf_core::InitialGuess::Core,
                            "mix" => mix_homo_lumo = true,
                            "read" | "always" | "save" | "local" | "only" | "alter"
                            | "extrapolate" | "tcheck" | "cards" | "nosymm" | "check"
                            | "lowsym" => {}
                            _ => {
                                return Err(EngineError::UnsupportedFeature(format!(
                                    "Guess={part} is not supported yet (supported: Guess=Sad, Guess=Core, Guess=Mix, Guess=Read)"
                                )));
                            }
                        }
                    }
                }
            }
            "pop" => {
                if let Some(o) = opt.as_deref() {
                    for part in o.split(',').map(str::trim).filter(|s| !s.is_empty()) {
                        match part {
                            "none" => print_population = false,
                            "regular" | "reg" | "mulliken" | "minimal" | "full" | "always"
                            | "hirshfeld" | "biorth" | "save" | "orbitals" | "dipole"
                            | "readrad" => print_population = true,
                            "chelpg" => {
                                print_population = true;
                                esp_charges = Some(EspChargeKind::ChelpG);
                            }
                            "mk" | "esp" => {
                                print_population = true;
                                esp_charges = Some(EspChargeKind::MerzKollman);
                            }
                            "nbo" | "npa" | "nboread" | "fullnbo" | "nbodel" | "ncs"
                            | "savenbo" => {
                                print_population = true;
                                nbo = true;
                            }
                            _ => {
                                return Err(EngineError::UnsupportedFeature(format!(
                                    "Pop={part} is not supported yet (supported: None, Regular, Mulliken, CHELPG, MK, NBO)"
                                )));
                            }
                        }
                    }
                }
            }
            _ => {
                return Err(EngineError::UnsupportedFeature(format!(
                    "route keyword '{token}' is not supported yet"
                )));
            }
        }
    }

    let (base_method, explicit_rhf) = method.unwrap_or((CalculationMethod::Rhf, false));
    let resolved_method = if let Some((tda, n_states)) = td_request {
        match base_method {
            CalculationMethod::Dft {
                functional,
                unrestricted: false,
            } => CalculationMethod::Tddft {
                functional,
                tda,
                n_states,
            },
            CalculationMethod::Dft {
                unrestricted: true, ..
            } => {
                return Err(EngineError::UnsupportedFeature(
                    "open-shell UTDDFT is not supported yet; use closed-shell singlet TD-DFT"
                        .into(),
                ));
            }
            CalculationMethod::Rhf => CalculationMethod::Cis { n_states },
            _ => {
                return Err(EngineError::UnsupportedFeature(
                    "TD/TDA keyword requires a closed-shell DFT functional or RHF".into(),
                ));
            }
        }
    } else {
        base_method
    };

    if !explicit_scf_tol {
        let is_energy_only_scf = job_kind == JobKind::SinglePoint
            && !nmr
            && matches!(
                resolved_method,
                CalculationMethod::Rhf
                    | CalculationMethod::Uhf
                    | CalculationMethod::Rohf
                    | CalculationMethod::Dft { .. }
            );
        if is_energy_only_scf {
            scf_config.energy_tol = 1.0e-9;
            scf_config.require_density_rms = false;
            scf_config.commutator_tol = Some(1.0e-5);
        } else {
            scf_config.energy_tol = 1.0e-8;
            scf_config.density_rms_tol = 1.0e-8;
            scf_config.require_density_rms = true;
            scf_config.commutator_tol = Some(1.0e-6);
        }
    }

    Ok(ParsedRoute {
        method: resolved_method,
        explicit_rhf,
        basis_name: basis_name.unwrap_or_else(|| "STO-3G".to_string()),
        basis_convention,
        job_kind,
        scf_config,
        dft_grid,
        dft_grid_explicit,
        df_mode,
        aux_basis,
        libxc_spec,
        symmetry_mode,
        symm_symmetrize,
        symm_reorient,
        empirical_dispersion_d3bj,
        dispersion_scheme,
        pcm,
        mix_homo_lumo,
        print_population,
        nmr,
        nmr_giao_requested,
        nmr_reference,
        esp_charges,
        nbo,
        raman,
        anharmonic,
        has_mod_redundant,
        opt_algorithm,
        geom_from_checkpoint,
        coord_bohr,
        angles_rad,
    })
}

fn parse_grid_token(g: &str) -> Result<GridLevel> {
    match g.to_ascii_lowercase().as_str() {
        "coarse" | "sg1" | "75302" => Ok(GridLevel::Coarse),
        "medium" => Ok(GridLevel::Medium),
        "fine" | "finegrid" | "99302" => Ok(GridLevel::Fine),
        "ultrafine" | "ultrafinegrid" | "99590" => Ok(GridLevel::UltraFine),
        "superfine" | "superfinegrid" | "150590" | "150974" | "175974" => Ok(GridLevel::SuperFine),
        _ if g.chars().all(|c| c.is_ascii_digit()) => Ok(GridLevel::UltraFine),
        _ => Err(EngineError::UnsupportedFeature(format!(
            "grid '{g}' is not supported (supported: Coarse, Medium, Fine, UltraFine)"
        ))),
    }
}

fn strip_disp_suffix(low: &str) -> (&str, Option<&'static str>) {
    if let Some(b) = low.strip_suffix("-d3bj") {
        (b, Some("d3bj"))
    } else if let Some(b) = low.strip_suffix("-d3") {
        (b, Some("d3zero"))
    } else if let Some(b) = low.strip_suffix("-d4-2b") {
        (b, Some("d4-2b"))
    } else if let Some(b) = low.strip_suffix("-d4s") {
        (b, Some("d4s"))
    } else if let Some(b) = low.strip_suffix("-d4") {
        (b, Some("d4"))
    } else {
        (low, None)
    }
}

fn try_parse_libxc_method(
    token: &str,
) -> Option<(CalculationMethod, bool, String, Option<&'static str>)> {
    let trimmed = token.trim();
    let low = trimmed.to_ascii_lowercase();
    if let Some(rest) = trimmed
        .strip_prefix("libxc:")
        .or_else(|| trimmed.strip_prefix("LIBXC:"))
    {
        return Some((
            CalculationMethod::Dft {
                functional: XcFunctional::Pbe,
                unrestricted: false,
            },
            false,
            format!("libxc:{rest}"),
            None,
        ));
    }
    let (base_low, disp) = strip_disp_suffix(&low);
    // Check exact aliases before stripping optional R/U prefix (so `r2scan` stays intact).
    let find_alias = |s: &str| {
        dft_core::LIBXC_ALIASES
            .iter()
            .find(|(a, _)| a.eq_ignore_ascii_case(s))
            .map(|(a, _)| (*a).to_string())
    };
    if let Some(alias) = find_alias(base_low) {
        return Some((
            CalculationMethod::Dft {
                functional: XcFunctional::Pbe,
                unrestricted: false,
            },
            false,
            alias,
            disp,
        ));
    }
    if let Some(rest) = base_low.strip_prefix('u')
        && let Some(alias) = find_alias(rest)
    {
        return Some((
            CalculationMethod::Dft {
                functional: XcFunctional::Pbe,
                unrestricted: true,
            },
            false,
            alias,
            disp,
        ));
    }
    if let Some(rest) = base_low.strip_prefix('r')
        && let Some(alias) = find_alias(rest)
    {
        return Some((
            CalculationMethod::Dft {
                functional: XcFunctional::Pbe,
                unrestricted: false,
            },
            true,
            alias,
            disp,
        ));
    }
    None
}

fn parse_method_token_ext(m: &str) -> Result<(CalculationMethod, bool, Option<&'static str>)> {
    let low = m.to_ascii_lowercase();
    let (base_low, disp) = strip_disp_suffix(&low);
    let (cm, expl) = parse_method_token(base_low)?;
    Ok((cm, expl, disp))
}

fn parse_method_token(m: &str) -> Result<(CalculationMethod, bool)> {
    let low_raw = m.to_ascii_lowercase();
    let low = low_raw
        .trim_end_matches("(full)")
        .trim_end_matches("(fc)")
        .trim_end_matches("(frozencore)")
        .to_string();
    match low.as_str() {
        "rhf" => Ok((CalculationMethod::Rhf, true)),
        "hf" => Ok((CalculationMethod::Rhf, false)),
        "uhf" => Ok((CalculationMethod::Uhf, false)),
        "rohf" => Ok((CalculationMethod::Rohf, true)),
        "mp2" | "rmp2" => Ok((CalculationMethod::Mp2, false)),
        "ump2" => Ok((CalculationMethod::Ump2, false)),
        "ccsd" | "rccsd" => Ok((
            CalculationMethod::Ccsd {
                triples: false,
                unrestricted: false,
            },
            false,
        )),
        "uccsd" => Ok((
            CalculationMethod::Ccsd {
                triples: false,
                unrestricted: true,
            },
            false,
        )),
        "cis" | "rcis" | "ucis" => Ok((CalculationMethod::Cis { n_states: 3 }, true)),
        _ => {
            let (restricted_flag, base) = if let Some(rest) = low.strip_prefix('r') {
                (Some(true), rest)
            } else if let Some(rest) = low.strip_prefix('u') {
                (Some(false), rest)
            } else {
                (None, low.as_str())
            };
            let func = match base {
                "svwn" | "svwn5" | "lsda" => XcFunctional::Svwn5,
                "pbe" | "pbepbe" => XcFunctional::Pbe,
                "blyp" => XcFunctional::Blyp,
                "b3lyp" => XcFunctional::B3lyp,
                "pbe0" | "pbe1pbe" | "be1pbe" | "pbeh1pbe" => XcFunctional::Pbe0,
                "tpss" | "tpsstpss" => XcFunctional::Tpss,
                "m062x" | "m06-2x" => XcFunctional::M062x,
                "wb97xd" | "wb97x-d" => XcFunctional::Wb97xd,
                _ => {
                    return Err(EngineError::UnsupportedFeature(format!(
                        "electronic structure method '{m}' is not supported yet (supported: RHF, HF, UHF, ROHF, MP2, UMP2, CCSD, CCSD(T), CASSCF, CIS, SVWN5, PBE, BLYP, B3LYP, PBE0, TPSS, M06-2X, wB97X-D)"
                    )));
                }
            };
            let (unrestricted, explicit_r) = match restricted_flag {
                Some(true) => (false, true),
                Some(false) => (true, false),
                None => (false, false),
            };
            Ok((
                CalculationMethod::Dft {
                    functional: func,
                    unrestricted,
                },
                explicit_r,
            ))
        }
    }
}

fn apply_scf_options(opt: Option<&str>, cfg: &mut RhfConfig) -> Result<bool> {
    let Some(opt_str) = opt else {
        return Ok(false);
    };
    let mut set_tol = false;
    for item in opt_str.split(',').map(str::trim).filter(|s| !s.is_empty()) {
        if item == "tight" {
            cfg.energy_tol = 1.0e-10;
            cfg.density_rms_tol = 1.0e-9;
            cfg.require_density_rms = true;
            set_tol = true;
        } else if item == "verytight" {
            cfg.energy_tol = 1.0e-12;
            cfg.density_rms_tol = 1.0e-10;
            cfg.require_density_rms = true;
            set_tol = true;
        } else if item == "novaracc"
            || item == "varacc"
            || item == "direct"
            || item == "conventional"
            || item == "incore"
            || item == "noincore"
            || item == "noincfock"
            || item == "qc"
            || item == "xqc"
            || item == "yqc"
            || item == "fermi"
            || item == "symm"
            || item == "nosymm"
            || item == "damp"
            || item == "nodamp"
            || item == "restart"
            || item == "intrep"
            || item == "dsymm"
            || item == "pass"
            || item == "singlepoint"
            || item == "sp"
            || item == "vshift"
            || item.starts_with("ninc=")
        {
            // accepted SCF control flags
        } else if let Some(n_str) = item.strip_prefix("maxcycle=") {
            cfg.max_cycles = n_str.parse().map_err(|_| {
                EngineError::UnsupportedFeature(format!("invalid SCF MaxCycle='{n_str}'"))
            })?;
        } else if let Some(n_str) = item.strip_prefix("conver=") {
            let n: i32 = n_str.parse().map_err(|_| {
                EngineError::UnsupportedFeature(format!("invalid SCF Conver='{n_str}'"))
            })?;
            cfg.density_rms_tol = 10.0_f64.powi(-n);
            cfg.energy_tol = 10.0_f64.powi(-(n + 1).min(12));
            cfg.require_density_rms = true;
            set_tol = true;
        } else if let Some(v_str) = item.strip_prefix("vshift=") {
            let v: f64 = v_str.parse().unwrap_or(250.0);
            cfg.level_shift_ha = Some((v / 1000.0).max(0.0));
        } else {
            return Err(EngineError::UnsupportedFeature(format!(
                "SCF option '{item}' is not supported yet"
            )));
        }
    }
    Ok(set_tol)
}

fn split_route_preserving_parens(route: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut depth = 0i32;
    for ch in route.chars() {
        match ch {
            '(' => {
                depth += 1;
                cur.push(ch);
            }
            ')' => {
                depth = (depth - 1).max(0);
                cur.push(ch);
            }
            c if (c.is_whitespace() || c == ',') && depth == 0 => {
                if !cur.is_empty() {
                    out.push(std::mem::take(&mut cur));
                }
            }
            _ => cur.push(ch),
        }
    }
    if !cur.is_empty() {
        out.push(cur);
    }
    out
}

fn split_keyword_option(token: &str) -> (String, Option<String>) {
    let eq_idx = token.find('=');
    let paren_idx = token.find('(');
    match (eq_idx, paren_idx) {
        (Some(eq), Some(par)) if eq < par => {
            let (k, v) = token.split_at(eq);
            let raw_v = v[1..].trim();
            let stripped =
                if let Some(inner) = raw_v.strip_prefix('(').and_then(|s| s.strip_suffix(')')) {
                    inner.trim().to_string()
                } else {
                    raw_v.to_string()
                };
            (k.trim().to_string(), Some(stripped))
        }
        (Some(eq), None) => {
            let (k, v) = token.split_at(eq);
            (k.trim().to_string(), Some(v[1..].trim().to_string()))
        }
        (_, Some(open_idx)) if token.ends_with(')') => {
            let k = token[..open_idx].trim().to_string();
            let v = token[open_idx + 1..token.len() - 1].trim().to_string();
            (k, Some(v))
        }
        _ => (token.to_string(), None),
    }
}

fn parse_cis_method(opt: Option<&str>) -> Result<CalculationMethod> {
    let mut n_states = 3usize;
    if let Some(o) = opt {
        for part in o.split(',').map(str::trim).filter(|s| !s.is_empty()) {
            if let Some(v) = part.strip_prefix("nstates=") {
                n_states = v.parse().map_err(|_| {
                    EngineError::UnsupportedFeature(format!("invalid CIS NStates='{v}'"))
                })?;
            } else if part.starts_with("root=")
                || matches!(
                    part,
                    "singlets"
                        | "singlet"
                        | "triplets"
                        | "triplet"
                        | "50-50"
                        | "all"
                        | "direct"
                        | "mo"
                        | "d"
                        | "icdiag"
                        | "alltrans"
                        | "read"
                )
            {
                // accepted cleanly
            } else {
                return Err(EngineError::UnsupportedFeature(format!(
                    "CIS option '{part}' is not supported yet (supported: NStates=K, Root=R)"
                )));
            }
        }
    }
    Ok(CalculationMethod::Cis { n_states })
}

fn parse_casscf_method(opt: Option<&str>) -> Result<CalculationMethod> {
    let o = opt.ok_or_else(|| {
        EngineError::InvalidGeometry(
            "CASSCF requires active space arguments CASSCF(n_elec,n_orb)".into(),
        )
    })?;
    let nums: Vec<usize> = o
        .split(',')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .filter_map(|s| s.parse::<usize>().ok())
        .collect();
    if nums.len() < 2 {
        return Err(EngineError::InvalidGeometry(format!(
            "invalid CASSCF active space '({o})' (expected CASSCF(n_elec,n_orb))"
        )));
    }
    Ok(CalculationMethod::Casscf {
        n_electrons: nums[0],
        n_orbitals: nums[1],
    })
}

struct ParsedOptFlags {
    preset: OptThresholdPreset,
    algorithm: OptAlgorithm,
    ts: bool,
    qst2: bool,
    qst3: bool,
    mod_redundant: bool,
}

fn parse_opt_options(opt: Option<&str>) -> Result<ParsedOptFlags> {
    let mut out = ParsedOptFlags {
        preset: OptThresholdPreset::Normal,
        algorithm: OptAlgorithm::TrustRadiusBfgs,
        ts: false,
        qst2: false,
        qst3: false,
        mod_redundant: false,
    };
    let Some(o) = opt else {
        return Ok(out);
    };
    for part in o.split(',').map(str::trim).filter(|s| !s.is_empty()) {
        match part {
            "tight" | "verytight" => out.preset = OptThresholdPreset::Tight,
            "loose" => out.preset = OptThresholdPreset::Loose,
            "ml" | "kriging" | "algorithm=ml" | "mlbfgs" => {
                out.algorithm = OptAlgorithm::MlKrigingBfgs
            }
            "bfgs" | "algorithm=bfgs" => out.algorithm = OptAlgorithm::TrustRadiusBfgs,
            "ts" | "saddle=1" => out.ts = true,
            "qst2" => {
                out.ts = true;
                out.qst2 = true;
            }
            "qst3" => {
                out.ts = true;
                out.qst3 = true;
            }
            "modredundant" | "addredundant" => out.mod_redundant = true,
            "normal" | "cartesian" | "calcfc" | "calcall" | "calchffc" | "rcfc" | "readfc"
            | "rfo" | "gdiis" | "gediis" | "newton" | "nomicro" | "z-matrix" | "redundant"
            | "noeigen" | "noeigentest" | "fp" | "ef" | "restart" | "readisotopes" | "notest"
            | "eigen" | "estm" | "ms" | "readcartesianfc" => {}
            _ if part.starts_with("maxcycles=") || part.starts_with("maxstep=") => {}
            _ => {
                return Err(EngineError::UnsupportedFeature(format!(
                    "Opt option '{part}' is not supported yet (supported: Tight, Loose, Normal, ML, TS, QST2, QST3, ModRedundant)"
                )));
            }
        }
    }
    Ok(out)
}

fn parse_scan_options(opt: Option<&str>) -> Result<ScanMode> {
    let Some(o) = opt else {
        return Ok(ScanMode::Relaxed);
    };
    let mut mode = ScanMode::Relaxed;
    for part in o.split(',').map(str::trim).filter(|s| !s.is_empty()) {
        match part {
            "rigid" => mode = ScanMode::Rigid,
            "relaxed" | "modredundant" | "restart" => mode = ScanMode::Relaxed,
            _ => {
                return Err(EngineError::UnsupportedFeature(format!(
                    "Scan option '{part}' is not supported (supported: Rigid, Relaxed)"
                )));
            }
        }
    }
    Ok(mode)
}

fn parse_irc_options(opt: Option<&str>) -> Result<(IrcDirection, usize, usize)> {
    let mut dir = IrcDirection::Both;
    let mut max_points = 10usize;
    let mut step_size_mbohr = 100usize; // 0.10 amu^(1/2)*Bohr default (Gaussian MaxPoints=10, StepSize=10 in 0.01 units)
    if let Some(o) = opt {
        for part in o.split(',').map(str::trim).filter(|s| !s.is_empty()) {
            if part == "forward" {
                dir = IrcDirection::Forward;
            } else if part == "reverse" {
                dir = IrcDirection::Reverse;
            } else if part == "both" {
                dir = IrcDirection::Both;
            } else if let Some(v) = part.strip_prefix("maxpoints=") {
                max_points = v.parse().map_err(|_| {
                    EngineError::UnsupportedFeature(format!("invalid IRC MaxPoints='{v}'"))
                })?;
            } else if let Some(v) = part.strip_prefix("stepsize=") {
                // Gaussian StepSize=N in units of 0.01 amu^(1/2)*Bohr
                let val: usize = v.parse().map_err(|_| {
                    EngineError::UnsupportedFeature(format!("invalid IRC StepSize='{v}'"))
                })?;
                step_size_mbohr = val * 10;
            } else if matches!(
                part,
                "calcfc"
                    | "rcfc"
                    | "lqa"
                    | "gs"
                    | "internal"
                    | "cartesian"
                    | "massweighted"
                    | "mw"
                    | "restart"
                    | "hpc"
                    | "euler"
                    | "dampedvelocityverlet"
                    | "dvv"
                    | "readcartesianfc"
            ) || part.starts_with("recalc=")
            {
                // default Gonzalez-Schlegel with FD Hessian
            } else {
                return Err(EngineError::UnsupportedFeature(format!(
                    "IRC option '{part}' is not supported (supported: Forward, Reverse, Both, MaxPoints=N, StepSize=N)"
                )));
            }
        }
    }
    Ok((dir, max_points.max(1), step_size_mbohr.max(10)))
}

fn parse_freq_options(opt: Option<&str>) -> Result<(usize, bool, bool)> {
    let Some(o) = opt else {
        return Ok((1, false, false));
    };
    let mut sym = 1usize;
    let mut raman = false;
    let mut anharm = false;
    for part in o.split(',').map(str::trim).filter(|s| !s.is_empty()) {
        if let Some(v) = part.strip_prefix("symmetry=") {
            sym = v.parse().map_err(|_| {
                EngineError::UnsupportedFeature(format!("invalid Freq Symmetry='{v}'"))
            })?;
        } else if part == "raman" {
            raman = true;
        } else if part == "noraman" {
            raman = false;
        } else if part == "anharmonic" || part == "anharm" {
            anharm = true;
        } else if matches!(
            part,
            "vcd"
                | "readiso"
                | "hpmodes"
                | "projected"
                | "internal"
                | "savenormalmodes"
                | "numer"
                | "analytic"
                | "anal"
                | "ro"
                | "vibrot"
                | "restart"
                | "fccards"
                | "modredundant"
                | "noanalytic"
                | "selectnormalmodes"
                | "hindrot"
                | "projection"
        ) || part.starts_with("step=")
            || part.starts_with("temp=")
            || part.starts_with("pressure=")
        {
            // accepted Freq options
        } else {
            return Err(EngineError::UnsupportedFeature(format!(
                "Freq option '{part}' is not supported yet (supported: Symmetry=N, Raman, NoRaman, Anharmonic)"
            )));
        }
    }
    Ok((sym.max(1), raman, anharm))
}

fn parse_td_options(opt: Option<&str>, default_tda: bool) -> Result<(bool, usize)> {
    let mut tda = default_tda;
    let mut n_states = 3usize;
    if let Some(o) = opt {
        for part in o.split(',').map(str::trim).filter(|s| !s.is_empty()) {
            if part == "tda" {
                tda = true;
            } else if matches!(
                part,
                "full"
                    | "rpa"
                    | "singlets"
                    | "singlet"
                    | "triplets"
                    | "triplet"
                    | "all"
                    | "sos"
                    | "50-50"
                    | "direct"
                    | "mo"
                    | "read"
                    | "eqsolv"
                    | "noneqsolv"
            ) || part.starts_with("root=")
                || part.starts_with("add=")
            {
                if part == "full" || part == "rpa" {
                    tda = false;
                }
            } else if let Some(v) = part.strip_prefix("nstates=") {
                n_states = v.parse().map_err(|_| {
                    EngineError::UnsupportedFeature(format!("invalid TD NStates='{v}'"))
                })?;
            } else {
                return Err(EngineError::UnsupportedFeature(format!(
                    "TD option '{part}' is not supported yet (supported: NStates=K, TDA, Full, Root=R)"
                )));
            }
        }
    }
    Ok((tda, n_states))
}

fn parse_scrf_options(opt: Option<&str>) -> Result<PcmConfig> {
    let mut cfg = PcmConfig::default();
    let Some(o) = opt else {
        return Ok(cfg);
    };
    for part in o.split(',').map(str::trim).filter(|s| !s.is_empty()) {
        if part == "pcm" || part == "cpcm" || part == "c-pcm" {
            cfg.kind = PcmKind::Cpcm;
        } else if part == "iefpcm" || part == "ief-pcm" {
            cfg.kind = PcmKind::IefPcm;
        } else if part == "cosmo" {
            cfg.kind = PcmKind::Cosmo;
        } else if part == "smd" {
            cfg.kind = PcmKind::Smd;
        } else if let Some(s_name) = part.strip_prefix("solvent=") {
            let (canon, eps) = PcmConfig::resolve_solvent(s_name)?;
            cfg.solvent_name = canon;
            cfg.dielectric_eps = eps;
        } else if let Some(eps_s) = part
            .strip_prefix("eps=")
            .or_else(|| part.strip_prefix("dielectric="))
        {
            cfg.dielectric_eps = eps_s.parse().map_err(|_| {
                EngineError::UnsupportedFeature(format!("invalid SCRF Eps='{eps_s}'"))
            })?;
            cfg.solvent_name = format!("Custom(eps={eps_s})");
        } else if matches!(
            part,
            "read" | "dipole" | "onsager" | "scipcm" | "externaliteration" | "nonequilibrium"
        ) || part.starts_with("radii=")
            || part.starts_with("surface=")
            || part.starts_with("a0=")
        {
            return Err(EngineError::UnsupportedFeature(format!(
                "SCRF option '{part}' is not implemented yet (supported: CPCM, IEFPCM, COSMO, SMD, Solvent=Name, Eps=Value)"
            )));
        } else {
            return Err(EngineError::UnsupportedFeature(format!(
                "SCRF option '{part}' is not supported yet (supported: CPCM, IEFPCM, COSMO, SMD, Solvent=Name, Eps=Value)"
            )));
        }
    }
    Ok(cfg)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_valid_gjf_and_rejects_unsupported_method() {
        let gjf = "\
%Mem=2GB
%NProcShared=4
%Chk=water.chk
#P RHF/6-31G(d) SCF=(Tight,MaxCycle=64)

Water single point

0 1
O  0.0000  0.0000  0.1173
H  0.0000  0.7572 -0.4692
H  0.0000 -0.7572 -0.4692

";
        let deck = parse_gjf(gjf).unwrap();
        assert_eq!(deck.basis_name, "6-31G(d)");
        assert_eq!(deck.link0.nproc_shared, Some(4));
        assert_eq!(deck.scf_config.max_cycles, 64);
        assert_eq!(deck.molecule.atoms.len(), 3);

        let bad_gjf = "# UCCSD/6-31G(d) FooBarOpt\n\nbad\n\n0 1\nH 0 0 0\nH 0 0 0.74\n";
        let err = parse_gjf(bad_gjf).unwrap_err();
        assert!(matches!(err, EngineError::UnsupportedFeature(_)));

        let p10_gjf = "#P wB97XD/LANL2DZ NMR Pop=(CHELPG,NBO) SCRF=(SMD,Solvent=Water)\n\nphase10\n\n0 1\nO 0 0 0.12\nH 0 0.75 -0.47\nH 0 -0.75 -0.47\n";
        let p10 = parse_gjf(p10_gjf).unwrap();
        assert!(p10.nmr && p10.nbo && p10.esp_charges == Some(EspChargeKind::ChelpG));
        assert_eq!(p10.pcm.as_ref().expect("pcm").kind, PcmKind::Smd);

        let ccsd_gjf = "# CCSD(T)/STO-3G\n\ncc\n\n0 1\nH 0 0 0\nH 0 0 0.74\n";
        let cc = parse_gjf(ccsd_gjf).unwrap();
        assert_eq!(
            cc.method,
            CalculationMethod::Ccsd {
                triples: true,
                unrestricted: false
            }
        );

        let cas_gjf =
            "# CASSCF(4,4)/STO-3G\n\ncas\n\n0 1\nO 0 0 0\nH 0 0.75 -0.5\nH 0 -0.75 -0.5\n";
        let cas = parse_gjf(cas_gjf).unwrap();
        assert_eq!(
            cas.method,
            CalculationMethod::Casscf {
                n_electrons: 4,
                n_orbitals: 4
            }
        );

        let phase4_gjf =
            "# B3LYP/6-31G(d) Opt=Tight Freq\n\nopt freq\n\n0 1\nH 0 0 0\nH 0 0 0.74\n";
        let p4 = parse_gjf(phase4_gjf).unwrap();
        assert!(matches!(
            p4.job_kind,
            JobKind::OptFreq {
                tight: OptThresholdPreset::Tight,
                symmetry_number: 1
            }
        ));

        let cis_gjf = "# CIS(NStates=5)/STO-3G\n\ncis\n\n0 1\nH 0 0 0\nH 0 0 0.74\n";
        let p_cis = parse_gjf(cis_gjf).unwrap();
        assert_eq!(p_cis.method, CalculationMethod::Cis { n_states: 5 });

        let ucis_gjf = "# ucis=(icdiag,alltrans)/STO-3G\n\nucis\n\n0 1\nH 0 0 0\nH 0 0 0.74\n";
        let p_ucis = parse_gjf(ucis_gjf).unwrap();
        assert_eq!(p_ucis.method, CalculationMethod::Cis { n_states: 3 });

        let multi = "\
%chk=step.chk
#P B3LYP/6-31G(d) Opt=ML

Step 1 Opt

0 1
H 0 0 0
H 0 0 0.9

--Link1--
%chk=step.chk
#P B3LYP/6-31G(d) Freq Geom=AllCheck Guess=Read

Step 2 Freq

";
        let steps = parse_multi_step_gjf(multi).expect("multi-step --Link1-- parses");
        assert_eq!(steps.len(), 2);
        assert_eq!(steps[0].opt_algorithm, OptAlgorithm::MlKrigingBfgs);
        assert!(steps[1].geom_from_checkpoint);
        assert_eq!(steps[1].molecule.atoms.len(), 2);
    }

    #[test]
    fn empirical_dispersion_nested_parens_parse() {
        let cases = [
            "#P B3LYP/6-31G(d) EmpiricalDispersion=GD3BJ(ATM)\n\nt\n\n0 1\nH 0 0 0\nH 0 0 0.74\n",
            "#P B3LYP/6-31G(d) empiricaldispersion=gd3bj(atm)\n\nt\n\n0 1\nH 0 0 0\nH 0 0 0.74\n",
            "#P Opt Freq B3LYP/6-31G(d) EmpiricalDispersion=GD3BJ(ATM) SCRF=(CPCM,Solvent=Water) Pop=(CHELPG,NBO)\n\nt\n\n0 1\nH 0 0 0\nH 0 0 0.74\n",
            "#P B3LYP/6-31G(d) EmpiricalDispersion=GD3(ATM)\n\nt\n\n0 1\nH 0 0 0\nH 0 0 0.74\n",
        ];
        for (i, gjf) in cases.iter().enumerate() {
            let d = parse_gjf(gjf).unwrap_or_else(|e| panic!("case {i} failed: {e}"));
            assert!(d.empirical_dispersion_d3bj);
            let expected = if i == 3 { "d3zero-atm" } else { "d3bj-atm" };
            assert_eq!(d.dispersion_scheme.as_deref(), Some(expected));
        }
    }

    #[test]
    fn d4_and_libxc_keywords_parse() {
        let d4 = parse_gjf(
            "#P B3LYP/6-31G(d) EmpiricalDispersion=D4\n\nt\n\n0 1\nH 0 0 0\nH 0 0 0.74\n",
        )
        .unwrap();
        assert!(!d4.empirical_dispersion_d3bj);
        assert_eq!(d4.dispersion_scheme.as_deref(), Some("d4"));

        let d4s = parse_gjf("#P PBE-D4/def2-SVP\n\nt\n\n0 1\nH 0 0 0\nH 0 0 0.74\n").unwrap();
        assert_eq!(d4s.dispersion_scheme.as_deref(), Some("d4"));

        let d42b = parse_gjf(
            "#P PBE/def2-SVP EmpiricalDispersion=D4(2B)\n\nt\n\n0 1\nH 0 0 0\nH 0 0 0.74\n",
        )
        .unwrap();
        assert_eq!(d42b.dispersion_scheme.as_deref(), Some("d4-2b"));

        let r2 = parse_gjf("#P r2SCAN-D4/def2-SVP\n\nt\n\n0 1\nH 0 0 0\nH 0 0 0.74\n").unwrap();
        assert_eq!(r2.libxc_spec.as_deref(), Some("r2SCAN"));
        assert_eq!(r2.dispersion_scheme.as_deref(), Some("d4"));

        let lx =
            parse_gjf("#P libxc:gga_x_pbe+gga_c_pbe/def2-SVP\n\nt\n\n0 1\nH 0 0 0\nH 0 0 0.74\n")
                .unwrap();
        assert_eq!(lx.libxc_spec.as_deref(), Some("libxc:gga_x_pbe+gga_c_pbe"));
    }

    #[test]
    fn scan_job_keyword_does_not_collide_with_scan_functional() {
        let hf_scan =
            parse_gjf("#P HF/STO-3G Scan\n\nt\n\n0 1\nH 0 0 0\nH 0 0 0.74\n\nB 1 2 S 2 0.1\n")
                .unwrap();
        assert_eq!(hf_scan.method, CalculationMethod::Rhf);
        assert_eq!(hf_scan.libxc_spec, None);
        assert!(matches!(hf_scan.job_kind, JobKind::Scan { .. }));

        let scan_before =
            parse_gjf("#P Scan B3LYP/6-31G(d)\n\nt\n\n0 1\nH 0 0 0\nH 0 0 0.74\n\nB 1 2 S 2 0.1\n")
                .unwrap();
        assert!(matches!(
            scan_before.method,
            CalculationMethod::Dft {
                functional: XcFunctional::B3lyp,
                ..
            }
        ));
        assert_eq!(scan_before.libxc_spec, None);
        assert!(matches!(scan_before.job_kind, JobKind::Scan { .. }));

        let scan_func = parse_gjf("#P SCAN/def2-SVP\n\nt\n\n0 1\nH 0 0 0\nH 0 0 0.74\n").unwrap();
        assert_eq!(scan_func.libxc_spec.as_deref(), Some("SCAN"));
        assert!(matches!(scan_func.job_kind, JobKind::SinglePoint));

        let both =
            parse_gjf("#P SCAN/def2-SVP Scan\n\nt\n\n0 1\nH 0 0 0\nH 0 0 0.74\n\nB 1 2 S 2 0.1\n")
                .unwrap();
        assert_eq!(both.libxc_spec.as_deref(), Some("SCAN"));
        assert!(matches!(both.job_kind, JobKind::Scan { .. }));
    }

    #[test]
    fn route_keyword_order_symmetry_and_ts_freq_audit() {
        let h2 = "0 1\nH 0 0 0\nH 0 0 0.74\n";
        let ts_freq = format!("#P HF/STO-3G Opt=TS Freq\n\nt\n\n{h2}");
        assert!(matches!(
            parse_gjf(&ts_freq),
            Err(EngineError::UnsupportedFeature(_))
        ));
        let of1 = parse_gjf(&format!("#P Opt Freq B3LYP/6-31G(d)\n\nt\n\n{h2}")).unwrap();
        let of2 = parse_gjf(&format!("#P B3LYP/6-31G(d) Freq Opt\n\nt\n\n{h2}")).unwrap();
        assert!(matches!(of1.job_kind, JobKind::OptFreq { .. }));
        assert!(matches!(of2.job_kind, JobKind::OptFreq { .. }));
        let r1 = parse_gjf(&format!(
            "#P r2scan/def2-SVP EmpiricalDispersion=D4\n\nt\n\n{h2}"
        ))
        .unwrap();
        let r2 = parse_gjf(&format!(
            "#P empiricaldispersion=d4 R2SCAN/def2-SVP\n\nt\n\n{h2}"
        ))
        .unwrap();
        assert_eq!(r1.libxc_spec.as_deref(), Some("r2SCAN"));
        assert_eq!(r2.libxc_spec.as_deref(), Some("r2SCAN"));
        assert_eq!(r1.dispersion_scheme.as_deref(), Some("d4"));
        assert_eq!(r2.dispersion_scheme.as_deref(), Some("d4"));
        let cc = parse_gjf(&format!(
            "#P CCSD(T)/6-31G(d) SCF=(Tight,MaxCycle=64)\n\nt\n\n{h2}"
        ))
        .unwrap();
        assert!(matches!(
            cc.method,
            CalculationMethod::Ccsd { triples: true, .. }
        ));
        let s_loose = parse_gjf(&format!(
            "#P HF/STO-3G Symmetry=(Loose,Symmetrize)\n\nt\n\n{h2}"
        ))
        .unwrap();
        assert_eq!(s_loose.symmetry_mode.as_deref(), Some("loose"));
        assert!(s_loose.symm_symmetrize);
        let s_off = parse_gjf(&format!("#P HF/STO-3G NoSymm\n\nt\n\n{h2}")).unwrap();
        assert_eq!(s_off.symmetry_mode.as_deref(), Some("off"));
    }
}
