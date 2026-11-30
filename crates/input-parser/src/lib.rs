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
    pub empirical_dispersion_d3bj: bool,
    pub pcm: Option<PcmConfig>,
    pub mix_homo_lumo: bool,
    pub print_population: bool,
    pub nmr: bool,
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
        steps.push(parse_gjf_single_step(chunk, step_idx, prev_mol)?);
    }
    Ok(steps)
}

/// Parse a Gaussian-style `.gjf` / `.com` input string into a validated [`ParsedJobDeck`] (Step 1).
///
/// Fails fast on unsupported Link 0 commands, unsupported route keywords, or invalid spin/geometry.
pub fn parse_gjf(input: &str) -> Result<ParsedJobDeck> {
    parse_gjf_single_step(input, 0, None)
}

fn parse_gjf_single_step(
    input: &str,
    step_idx: usize,
    prev_molecule: Option<&Molecule>,
) -> Result<ParsedJobDeck> {
    let lines: Vec<&str> = input.lines().collect();
    let mut idx = 0usize;

    // 1. Link 0 directives (%)
    let mut link0 = Link0Directives::default();
    while idx < lines.len() {
        let trimmed = lines[idx].trim();
        if trimmed.is_empty() {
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
        return Err(EngineError::UnsupportedFeature("missing route section (# ...)".into()));
    }
    let route_line = route_parts.join(" ");
    let route = parse_route_tokens(&route_line)?;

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
            format!("OpenQC-RS Step {}", step_idx + 1)
        } else {
            "OpenQC-RS Job".to_string()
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
        // 4. Charge and multiplicity + coordinates block
        let mol1 = parse_geometry_block(&lines, &mut idx, &title)?;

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
            secondary_molecules.push(parse_geometry_block(&lines, &mut idx, &sub_name)?);
        }

        // Trailing sections: ModRedundant / Scan coordinates and/or Gen / GenECP basis block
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

        if need_modred && !remaining_blocks.is_empty() {
            // If first block looks like ModRedundant directives (`B/A/D ...`), parse it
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
        } else if !remaining_blocks.is_empty() {
            let preview = remaining_blocks[0].lines().next().unwrap_or("");
            return Err(EngineError::UnsupportedFeature(format!(
                "unsupported trailing input section starting with '{preview}'"
            )));
        }

        mol1
    };

    let mult = molecule.multiplicity.0;
    // Standard Gaussian/PySCF behavior: bare `HF` defaults to UHF when multiplicity > 1
    let resolved_method = match (route.explicit_rhf, route.method) {
        (true, CalculationMethod::Rhf) => CalculationMethod::Rhf,
        (false, CalculationMethod::Rhf) if mult > 1 => CalculationMethod::Uhf,
        (false, CalculationMethod::Dft { functional, unrestricted: false }) if mult > 1 => {
            CalculationMethod::Dft {
                functional,
                unrestricted: true,
            }
        }
        (_, CalculationMethod::Mp2) if mult > 1 => CalculationMethod::Ump2,
        (_, CalculationMethod::Ccsd { triples, unrestricted: false }) if mult > 1 => {
            CalculationMethod::Ccsd {
                triples,
                unrestricted: true,
            }
        }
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
        empirical_dispersion_d3bj: route.empirical_dispersion_d3bj,
        pcm: route.pcm,
        mix_homo_lumo: route.mix_homo_lumo,
        print_population: route.print_population,
        nmr: route.nmr,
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

fn parse_geometry_block(lines: &[&str], idx: &mut usize, title: &str) -> Result<Molecule> {
    while *idx < lines.len() && lines[*idx].trim().is_empty() {
        *idx += 1;
    }
    let cm_line = lines.get(*idx).map(|s| s.trim()).ok_or_else(|| {
        EngineError::InvalidGeometry("missing charge and spin multiplicity line".into())
    })?;
    *idx += 1;
    let cm_parts: Vec<&str> = cm_line.split_whitespace().collect();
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

    let mut atoms = Vec::new();
    while *idx < lines.len() {
        let trimmed = lines[*idx].trim();
        *idx += 1;
        if trimmed.is_empty() {
            break;
        }
        let parts: Vec<&str> = trimmed.split_whitespace().collect();
        if parts[0].eq_ignore_ascii_case("Tv") {
            return Err(EngineError::UnsupportedFeature(
                "periodic boundary condition (Tv) translation vectors are not supported yet".into(),
            ));
        }
        if parts.len() < 4 {
            return Err(EngineError::InvalidGeometry(format!(
                "expected Cartesian coordinate line '<Element> <x> <y> <z>', got '{trimmed}'"
            )));
        }
        let element_token = parts[0].split(['(', '-', '=']).next().unwrap_or(parts[0]);
        let element = Element::from_symbol(element_token)?;
        let (x_str, y_str, z_str, frozen) = if parts.len() >= 5 && parts[1].parse::<i32>().is_ok() {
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
        let mut atom = Atom::from_angstrom(element, [x, y, z]);
        atom.frozen = frozen;
        atoms.push(atom);
    }

    Molecule::new(title.to_string(), atoms, Charge(charge), SpinMultiplicity(mult))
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
                    return Err(EngineError::InvalidGeometry(format!("bad ModRedundant bond: {line}")));
                }
                (
                    InternalPrimitive::Bond(parse_atom_idx(toks[1])?, parse_atom_idx(toks[2])?),
                    3,
                )
            }
            "A" => {
                if toks.len() < 4 {
                    return Err(EngineError::InvalidGeometry(format!("bad ModRedundant angle: {line}")));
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
                    return Err(EngineError::InvalidGeometry(format!("bad ModRedundant dihedral: {line}")));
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
    let (key, val) = match body.split_once('=') {
        Some((k, v)) => (k.trim().to_ascii_lowercase(), Some(v.trim().to_string())),
        None => (body.trim().to_ascii_lowercase(), None),
    };
    match key.as_str() {
        "mem" => link0.memory_spec = val,
        "nprocshared" | "nproc" => {
            let n = val
                .as_deref()
                .and_then(|s| s.parse::<usize>().ok())
                .ok_or_else(|| EngineError::UnsupportedFeature(format!("invalid %NProcShared: {line}")))?;
            link0.nproc_shared = Some(n);
        }
        "chk" => link0.chk_file = val,
        "oldchk" => link0.old_chk_file = val,
        "nosave" => link0.no_save = true,
        "nproclinda" | "kjob" | "rwf" => {
            return Err(EngineError::UnsupportedFeature(format!(
                "Link 0 directive '{line}' is not supported in Phase 3 MVP"
            )));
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
    empirical_dispersion_d3bj: bool,
    pcm: Option<PcmConfig>,
    mix_homo_lumo: bool,
    print_population: bool,
    nmr: bool,
    esp_charges: Option<EspChargeKind>,
    nbo: bool,
    raman: bool,
    anharmonic: bool,
    has_mod_redundant: bool,
    opt_algorithm: OptAlgorithm,
    geom_from_checkpoint: bool,
}

fn parse_route_tokens(route: &str) -> Result<ParsedRoute> {
    let tokens = split_route_preserving_parens(route);
    let mut method: Option<(CalculationMethod, bool)> = None;
    let mut basis_name: Option<String> = None;
    let mut basis_convention: Option<BasisConvention> = None;
    let mut job_kind = JobKind::SinglePoint;
    let mut scf_config = RhfConfig::default();
    let mut dft_grid = GridLevel::UltraFine;
    let mut empirical_dispersion_d3bj = false;
    let mut pcm: Option<PcmConfig> = None;
    let mut td_request: Option<(bool, usize)> = None;
    let mut mix_homo_lumo = false;
    let mut print_population = true;
    let mut nmr = false;
    let mut esp_charges: Option<EspChargeKind> = None;
    let mut nbo = false;
    let mut raman = false;
    let mut anharmonic = false;
    let mut has_mod_redundant = false;
    let mut opt_algorithm = OptAlgorithm::TrustRadiusBfgs;
    let mut geom_from_checkpoint = false;

    for token in tokens {
        // Method/Basis slash syntax (e.g., RHF/6-31G(d), CCSD(T)/6-31G(d), CASSCF(4,4)/STO-3G, M06-2X/def2-SVP, HF/GenECP)
        if let Some((m_part, b_part)) = token.split_once('/') {
            if !m_part.is_empty() {
                let m_low = m_part.to_ascii_lowercase();
                if m_low == "ccsd(t)" || m_low == "uccsd(t)" || m_low == "rccsd(t)" {
                    let unres = m_low.starts_with('u');
                    method = Some((
                        CalculationMethod::Ccsd {
                            triples: true,
                            unrestricted: unres,
                        },
                        !unres,
                    ));
                } else {
                    let (m_kw, m_opt) = split_keyword_option(&m_low);
                    if m_kw == "cis" {
                        method = Some((parse_cis_method(m_opt.as_deref())?, true));
                    } else if m_kw == "casscf" || m_kw == "cas" {
                        method = Some((parse_casscf_method(m_opt.as_deref())?, true));
                    } else {
                        let (parsed_m, expl_r, has_d3) = parse_method_token_ext(m_part)?;
                        method = Some((parsed_m, expl_r));
                        empirical_dispersion_d3bj |= has_d3;
                    }
                }
            }
            if !b_part.is_empty() {
                basis_name = Some(b_part.to_string());
            }
            continue;
        }

        let lower = token.to_ascii_lowercase();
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

        match kw.as_str() {
            "rhf" | "hf" | "uhf" | "rohf" | "mp2" | "rmp2" | "ump2" | "ccsd" | "rccsd"
            | "uccsd" | "svwn" | "svwn5" | "pbe" | "pbepbe" | "blyp" | "b3lyp" | "pbe0"
            | "pbe1pbe" | "tpss" | "tpsstpss" | "m062x" | "m06-2x" | "wb97xd" | "wb97x-d"
            | "rsvwn5" | "rpbe" | "rblyp" | "rb3lyp" | "rpbe0" | "rtpss" | "rm062x"
            | "rm06-2x" | "rwb97xd" | "usvwn5" | "upbe" | "ublyp" | "ub3lyp" | "upbe0"
            | "utpss" | "um062x" | "um06-2x" | "uwb97xd" | "b3lyp-d3" | "b3lyp-d3bj"
            | "pbe-d3" | "pbe-d3bj" | "blyp-d3" | "blyp-d3bj" | "pbe0-d3" | "pbe0-d3bj"
            | "tpss-d3" | "tpss-d3bj" => {
                let (parsed_m, expl_r, has_d3) = parse_method_token_ext(&kw)?;
                method = Some((parsed_m, expl_r));
                empirical_dispersion_d3bj |= has_d3;
            }
            "cis" => method = Some((parse_cis_method(opt.as_deref())?, true)),
            "casscf" | "cas" => method = Some((parse_casscf_method(opt.as_deref())?, true)),
            "td" | "tddft" => td_request = Some(parse_td_options(opt.as_deref(), false)?),
            "tda" => td_request = Some(parse_td_options(opt.as_deref(), true)?),
            "empiricaldispersion" => {
                if let Some(o) = opt.as_deref() {
                    match o {
                        "gd3bj" | "gd3" | "d3bj" | "d3" => empirical_dispersion_d3bj = true,
                        "none" => empirical_dispersion_d3bj = false,
                        _ => {
                            return Err(EngineError::UnsupportedFeature(format!(
                                "EmpiricalDispersion={o} is not supported yet (supported: GD3BJ, None)"
                            )));
                        }
                    }
                } else {
                    empirical_dispersion_d3bj = true;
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
                let (symmetry_number, req_raman, req_anharm) =
                    parse_freq_options(opt.as_deref())?;
                raman |= req_raman;
                anharmonic |= req_anharm;
                job_kind = match job_kind {
                    JobKind::Opt { tight } | JobKind::OptFreq { tight, .. } => JobKind::OptFreq {
                        tight,
                        symmetry_number,
                    },
                    _ => JobKind::Freq { symmetry_number },
                };
            }
            "nmr" => {
                if let Some(o) = opt.as_deref() {
                    match o {
                        "giao" | "csgt" | "igaim" | "all" => {}
                        _ => {
                            return Err(EngineError::UnsupportedFeature(format!(
                                "NMR option '{o}' is not supported (supported: GIAO, CSGT)"
                            )));
                        }
                    }
                }
                nmr = true;
            }
            "5d" | "7f" => basis_convention = Some(BasisConvention::Spherical),
            "6d" | "10f" => basis_convention = Some(BasisConvention::Cartesian),
            "nosymm" | "nosymmetry" => {}
            "geom" => {
                if let Some(o) = opt.as_deref() {
                    for part in o.split(',').map(str::trim).filter(|s| !s.is_empty()) {
                        match part {
                            "connectivity" | "coord" | "nocrowd" | "printinputorient" => {}
                            "check" | "checkpoint" | "allcheck" => geom_from_checkpoint = true,
                            "modredundant" => has_mod_redundant = true,
                            _ => {
                                return Err(EngineError::UnsupportedFeature(format!(
                                    "Geom option '{part}' is not supported yet (supported: Check, AllCheck, Connectivity, ModRedundant)"
                                )));
                            }
                        }
                    }
                }
            }
            "scf" => apply_scf_options(opt.as_deref(), &mut scf_config)?,
            "int" | "integral" => {
                if let Some(o) = opt.as_deref() {
                    for part in o.split(',').map(str::trim) {
                        if let Some(g) = part.strip_prefix("grid=") {
                            dft_grid = parse_grid_token(g)?;
                        } else if part != "grid" {
                            dft_grid = parse_grid_token(part)?;
                        }
                    }
                }
            }
            "guess" => {
                if let Some(o) = opt.as_deref() {
                    for part in o.split(',').map(str::trim).filter(|s| !s.is_empty()) {
                        match part {
                            "sad" | "atom" | "harris" => scf_config.guess = scf_core::InitialGuess::Sad,
                            "core" | "hcore" => scf_config.guess = scf_core::InitialGuess::Core,
                            "mix" => mix_homo_lumo = true,
                            "read" => scf_config.guess = scf_core::InitialGuess::Sad,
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
                            "regular" | "mulliken" | "minimal" | "full" => print_population = true,
                            "chelpg" => {
                                print_population = true;
                                esp_charges = Some(EspChargeKind::ChelpG);
                            }
                            "mk" | "esp" => {
                                print_population = true;
                                esp_charges = Some(EspChargeKind::MerzKollman);
                            }
                            "nbo" | "npa" | "nboread" | "fullnbo" => {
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
                unrestricted: true,
                ..
            } => {
                return Err(EngineError::UnsupportedFeature(
                    "open-shell UTDDFT is not supported yet; use closed-shell singlet TD-DFT".into(),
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

    Ok(ParsedRoute {
        method: resolved_method,
        explicit_rhf,
        basis_name: basis_name.unwrap_or_else(|| "STO-3G".to_string()),
        basis_convention,
        job_kind,
        scf_config,
        dft_grid,
        empirical_dispersion_d3bj,
        pcm,
        mix_homo_lumo,
        print_population,
        nmr,
        esp_charges,
        nbo,
        raman,
        anharmonic,
        has_mod_redundant,
        opt_algorithm,
        geom_from_checkpoint,
    })
}

fn parse_grid_token(g: &str) -> Result<GridLevel> {
    match g.to_ascii_lowercase().as_str() {
        "coarse" => Ok(GridLevel::Coarse),
        "medium" => Ok(GridLevel::Medium),
        "fine" | "finegrid" => Ok(GridLevel::Fine),
        "ultrafine" | "ultrafinegrid" => Ok(GridLevel::UltraFine),
        _ => Err(EngineError::UnsupportedFeature(format!(
            "grid '{g}' is not supported (supported: Coarse, Medium, Fine, UltraFine)"
        ))),
    }
}

fn parse_method_token_ext(m: &str) -> Result<(CalculationMethod, bool, bool)> {
    let low = m.to_ascii_lowercase();
    let (base_low, has_d3) = if let Some(b) = low.strip_suffix("-d3bj") {
        (b, true)
    } else if let Some(b) = low.strip_suffix("-d3") {
        (b, true)
    } else {
        (low.as_str(), false)
    };
    let (cm, expl) = parse_method_token(base_low)?;
    Ok((cm, expl, has_d3))
}

fn parse_method_token(m: &str) -> Result<(CalculationMethod, bool)> {
    let low = m.to_ascii_lowercase();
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
        "cis" => Ok((CalculationMethod::Cis { n_states: 3 }, true)),
        _ => {
            let (restricted_flag, base) = if let Some(rest) = low.strip_prefix('r') {
                (Some(true), rest)
            } else if let Some(rest) = low.strip_prefix('u') {
                (Some(false), rest)
            } else {
                (None, low.as_str())
            };
            let func = match base {
                "svwn" | "svwn5" => XcFunctional::Svwn5,
                "pbe" | "pbepbe" => XcFunctional::Pbe,
                "blyp" => XcFunctional::Blyp,
                "b3lyp" => XcFunctional::B3lyp,
                "pbe0" | "pbe1pbe" => XcFunctional::Pbe0,
                "tpss" | "tpsstpss" => XcFunctional::Tpss,
                "m062x" | "m06-2x" => XcFunctional::M062x,
                "wb97xd" | "wb97x-d" | "wb97x" => XcFunctional::Wb97xd,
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

fn apply_scf_options(opt: Option<&str>, cfg: &mut RhfConfig) -> Result<()> {
    let Some(opt_str) = opt else {
        return Ok(());
    };
    for item in opt_str.split(',').map(str::trim).filter(|s| !s.is_empty()) {
        if item == "tight" {
            cfg.energy_tol = 1.0e-10;
            cfg.density_rms_tol = 1.0e-9;
        } else if item == "verytight" {
            cfg.energy_tol = 1.0e-12;
            cfg.density_rms_tol = 1.0e-10;
        } else if item == "novaracc" || item == "direct" {
            // direct SCF is already the default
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
        } else {
            return Err(EngineError::UnsupportedFeature(format!(
                "SCF option '{item}' is not supported yet"
            )));
        }
    }
    Ok(())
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
            let stripped = v[1..].trim_start_matches('(').trim_end_matches(')').to_string();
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
            } else if part.starts_with("root=") || part == "singlets" {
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
        EngineError::InvalidGeometry("CASSCF requires active space arguments CASSCF(n_elec,n_orb)".into())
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
            "ml" | "kriging" | "algorithm=ml" | "mlbfgs" => out.algorithm = OptAlgorithm::MlKrigingBfgs,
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
            "normal" | "cartesian" | "calcfc" | "calcall" | "noeigen" | "noeigentest" => {}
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
            "relaxed" | "modredundant" => mode = ScanMode::Relaxed,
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
            } else if part == "calcfc" || part == "rcfc" || part == "lqa" || part == "gs" {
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
            } else if part == "full" || part == "rpa" || part == "singlets" || part.starts_with("root=") {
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
        } else if let Some(eps_s) = part.strip_prefix("eps=") {
            cfg.dielectric_eps = eps_s.parse().map_err(|_| {
                EngineError::UnsupportedFeature(format!("invalid SCRF Eps='{eps_s}'"))
            })?;
            cfg.solvent_name = format!("Custom(eps={eps_s})");
        } else {
            return Err(EngineError::UnsupportedFeature(format!(
                "SCRF option '{part}' is not supported yet (supported: CPCM, IEFPCM, COSMO, Solvent=Name, Eps=Value)"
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

        let cas_gjf = "# CASSCF(4,4)/STO-3G\n\ncas\n\n0 1\nO 0 0 0\nH 0 0.75 -0.5\nH 0 -0.75 -0.5\n";
        let cas = parse_gjf(cas_gjf).unwrap();
        assert_eq!(
            cas.method,
            CalculationMethod::Casscf {
                n_electrons: 4,
                n_orbitals: 4
            }
        );

        let phase4_gjf = "# B3LYP/6-31G(d) Opt=Tight Freq\n\nopt freq\n\n0 1\nH 0 0 0\nH 0 0 0.74\n";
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
}
