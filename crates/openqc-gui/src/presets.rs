//! Built-in sample Gaussian-style `.gjf` templates, route builder, and structured
//! multi-step (`--Link1--`) section helpers for `openqc-gui`.

/// Named starter calculation deck shown in the OpenQC Desktop GUI.
#[derive(Debug, Clone, Copy)]
pub struct SampleDeck {
    pub label: &'static str,
    pub stem: &'static str,
    pub gjf: &'static str,
}

pub const SAMPLE_DECKS: &[SampleDeck] = &[
    SampleDeck {
        label: "H2O: B3LYP/6-31G(d) Opt+Freq",
        stem: "water_opt_freq",
        gjf: "%mem=2GB\n%nprocshared=4\n#P B3LYP/6-31G(d) Opt Freq\n\nWater Geometry Optimization & Frequencies\n\n0 1\nO    0.000000    0.000000    0.150000\nH    0.000000    0.800000   -0.470000\nH    0.000000   -0.800000   -0.470000\n\n",
    },
    SampleDeck {
        label: "H2O: ML-Kriging Opt=ML -> Freq (--Link1--)",
        stem: "water_ml_link1",
        gjf: "%mem=2GB\n%nprocshared=4\n#P B3LYP/6-31G(d) Opt=ML\n\nStep 1: ML-Kriging Surrogate Geometry Optimization\n\n0 1\nO    0.000000    0.000000    0.150000\nH    0.000000    0.800000   -0.470000\nH    0.000000   -0.800000   -0.470000\n\n--Link1--\n%mem=2GB\n%nprocshared=4\n#P B3LYP/6-31G(d) Freq Geom=AllCheck Guess=Read\n\nStep 2: Harmonic Frequency & RRHO Thermochemistry\n\n",
    },
    SampleDeck {
        label: "H2O: RHF/6-31G(d) Single Point",
        stem: "water_rhf",
        gjf: "%mem=1GB\n%nprocshared=4\n#P RHF/6-31G(d)\n\nWater RHF Single Point\n\n0 1\nO    0.000000    0.000000    0.117300\nH    0.000000    0.757200   -0.469200\nH    0.000000   -0.757200   -0.469200\n\n",
    },
    SampleDeck {
        label: "H2O (Aqueous): B3LYP/6-31G(d) C-PCM",
        stem: "water_cpcm",
        gjf: "%mem=2GB\n%nprocshared=4\n#P B3LYP/6-31G(d) SCRF=(CPCM,Solvent=Water)\n\nWater in Aqueous SwiG C-PCM Continuum\n\n0 1\nO    0.000000    0.000000    0.117300\nH    0.000000    0.757200   -0.469200\nH    0.000000   -0.757200   -0.469200\n\n",
    },
    SampleDeck {
        label: "O2 Triplet: ROHF/6-31G(d)",
        stem: "o2_rohf",
        gjf: "%mem=1GB\n%nprocshared=4\n#P ROHF/6-31G(d)\n\nTriplet Dioxygen ROHF\n\n0 3\nO    0.000000    0.000000    0.605000\nO    0.000000    0.000000   -0.605000\n\n",
    },
    SampleDeck {
        label: "H2O: TD-B3LYP(NStates=4)/6-31G(d)",
        stem: "water_tddft",
        gjf: "%mem=2GB\n%nprocshared=4\n#P B3LYP/6-31G(d) TD=(NStates=4)\n\nWater Singlet Casida TD-DFT Excited States\n\n0 1\nO    0.000000    0.000000    0.117300\nH    0.000000    0.757200   -0.469200\nH    0.000000   -0.757200   -0.469200\n\n",
    },
    SampleDeck {
        label: "NH3: MP2/6-31G(d) Correlation",
        stem: "nh3_mp2",
        gjf: "%mem=2GB\n%nprocshared=4\n#P MP2/6-31G(d)\n\nAmmonia Restricted MP2 Energy\n\n0 1\nN    0.000000    0.000000    0.116000\nH    0.000000    0.939000   -0.271000\nH    0.813000   -0.469500   -0.271000\nH   -0.813000   -0.469500   -0.271000\n\n",
    },
    SampleDeck {
        label: "H2O: CCSD(T)/STO-3G",
        stem: "water_ccsdt",
        gjf: "%mem=2GB\n%nprocshared=4\n#P CCSD(T)/STO-3G\n\nWater Coupled-Cluster CCSD(T)\n\n0 1\nO    0.000000    0.000000    0.117300\nH    0.000000    0.757200   -0.469200\nH    0.000000   -0.757200   -0.469200\n\n",
    },
    SampleDeck {
        label: "H2O: CASSCF(4,4)/6-31G(d)",
        stem: "water_casscf",
        gjf: "%mem=2GB\n%nprocshared=4\n#P CASSCF(4,4)/6-31G(d)\n\nWater Multiconfigurational CASSCF(4,4)\n\n0 1\nO    0.000000    0.000000    0.117300\nH    0.000000    0.757200   -0.469200\nH    0.000000   -0.757200   -0.469200\n\n",
    },
    SampleDeck {
        label: "H2O: M06-2X/6-31G(d) NMR Pop=(CHELPG,NBO) SMD",
        stem: "water_nmr_nbo_smd",
        gjf: "%mem=2GB\n%nprocshared=4\n#P M06-2X/6-31G(d) NMR Pop=(CHELPG,NBO) SCRF=(SMD,Solvent=Water)\n\nWater Meta-GGA NMR, NBO, CHELPG, SMD Solvation\n\n0 1\nO    0.000000    0.000000    0.117300\nH    0.000000    0.757200   -0.469200\nH    0.000000   -0.757200   -0.469200\n\n",
    },
    SampleDeck {
        label: "HI: B3LYP/LANL2DZ ECP Heavy-Element",
        stem: "hi_lanl2dz",
        gjf: "%mem=2GB\n%nprocshared=4\n#P B3LYP/LANL2DZ\n\nHydrogen Iodide ECP Relativistic Valence Calculation\n\n0 1\nH    0.000000    0.000000    0.000000\nI    0.000000    0.000000    1.609000\n\n",
    },
];

/// Structured fields corresponding to one Job Entry / `--Link1--` step.
#[derive(Debug, Clone, Default)]
pub struct JobStepForm {
    pub link0_section: String,
    pub route_section: String,
    pub title_section: String,
    pub charge_mult: String,
    pub molecule_spec: String,
}

impl JobStepForm {
    /// Parse a single `.gjf` step (without `--Link1--`) into structured separated sections.
    #[must_use]
    pub fn from_single_step(step_text: &str) -> Self {
        let lines: Vec<&str> = step_text.lines().collect();
        let mut idx = 0usize;
        let mut link0 = Vec::new();
        while idx < lines.len() {
            let t = lines[idx].trim();
            if t.is_empty() {
                idx += 1;
                continue;
            }
            if !t.starts_with('%') {
                break;
            }
            link0.push(t.to_string());
            idx += 1;
        }
        let mut route = Vec::new();
        while idx < lines.len() {
            let t = lines[idx].trim();
            if t.is_empty() {
                if !route.is_empty() {
                    idx += 1;
                    break;
                }
                idx += 1;
                continue;
            }
            route.push(t.to_string());
            idx += 1;
        }
        let mut title = Vec::new();
        while idx < lines.len() {
            let t = lines[idx].trim();
            idx += 1;
            if t.is_empty() {
                break;
            }
            title.push(t.to_string());
        }
        while idx < lines.len() && lines[idx].trim().is_empty() {
            idx += 1;
        }
        let charge_mult = lines
            .get(idx)
            .map(|s| s.trim().to_string())
            .unwrap_or_default();
        if idx < lines.len() {
            idx += 1;
        }
        let mut mol = Vec::new();
        while idx < lines.len() {
            let t = lines[idx].trim();
            idx += 1;
            if t.is_empty() {
                break;
            }
            mol.push(t.to_string());
        }
        Self {
            link0_section: link0.join("\n"),
            route_section: route.join("\n"),
            title_section: title.join("\n"),
            charge_mult,
            molecule_spec: mol.join("\n"),
        }
    }

    #[must_use]
    pub fn to_gjf_step(&self) -> String {
        let mut out = String::new();
        if !self.link0_section.trim().is_empty() {
            out.push_str(self.link0_section.trim());
            out.push('\n');
        }
        let r = self.route_section.trim();
        if !r.is_empty() {
            out.push_str(r);
            out.push_str("\n\n");
        }
        let t = if self.title_section.trim().is_empty() {
            "OpenQC Calculation"
        } else {
            self.title_section.trim()
        };
        out.push_str(t);
        out.push_str("\n\n");
        if !self.charge_mult.trim().is_empty() {
            out.push_str(self.charge_mult.trim());
            out.push('\n');
        }
        if !self.molecule_spec.trim().is_empty() {
            out.push_str(self.molecule_spec.trim());
            out.push_str("\n\n");
        } else {
            out.push('\n');
        }
        out
    }
}

/// Split a full (possibly multi-step `--Link1--`) `.gjf` deck into structured forms.
#[must_use]
pub fn split_gjf_sections(gjf_text: &str) -> Vec<JobStepForm> {
    let mut chunks = Vec::new();
    let mut cur = String::new();
    for line in gjf_text.lines() {
        if line.trim().eq_ignore_ascii_case("--Link1--") {
            if !cur.trim().is_empty() {
                chunks.push(std::mem::take(&mut cur));
            }
        } else {
            cur.push_str(line);
            cur.push('\n');
        }
    }
    if !cur.trim().is_empty() || chunks.is_empty() {
        chunks.push(cur);
    }
    chunks
        .into_iter()
        .map(|c| JobStepForm::from_single_step(&c))
        .collect()
}

/// Reassemble multi-step structured sections back into a canonical `.gjf` string.
#[must_use]
pub fn reassemble_gjf_sections(steps: &[JobStepForm]) -> String {
    steps
        .iter()
        .map(JobStepForm::to_gjf_step)
        .collect::<Vec<_>>()
        .join("--Link1--\n")
}

/// Structured Gaussian-16W-style route/Link0 parameters that synthesize/update a `.gjf` deck.
#[derive(Debug, Clone)]
pub struct RouteBuilderState {
    pub mem_spec: String,
    pub nproc: usize,
    pub job_kind: &'static str,
    pub method: &'static str,
    pub basis: &'static str,
    #[allow(dead_code)]
    pub dispersion_d3bj: bool,
    pub solvation: &'static str,
    pub solvent: &'static str,
    pub grid: &'static str,
    pub scf_tight: bool,
    pub opt_algorithm: &'static str,
    pub nmr: bool,
    pub pop_chelpg: bool,
    pub pop_nbo: bool,
}

impl Default for RouteBuilderState {
    fn default() -> Self {
        Self {
            mem_spec: "16GB".into(),
            nproc: 12,
            job_kind: "Opt Freq",
            method: "B3LYP",
            basis: "6-31G(d)",
            dispersion_d3bj: false,
            solvation: "None",
            solvent: "Water",
            grid: "UltraFine",
            scf_tight: false,
            opt_algorithm: "TrustRadius BFGS",
            nmr: false,
            pop_chelpg: false,
            pop_nbo: false,
        }
    }
}

impl RouteBuilderState {
    /// Replaces or prepends the `%mem`, `%nprocshared`, and `#P ...` route section of Step 1
    /// in `existing_gjf`, preserving title, geometry, and any trailing `--Link1--` steps.
    #[must_use]
    pub fn apply_to_gjf(&self, existing_gjf: &str) -> String {
        let (method_tok, extra_tok, is_dft) = match self.method {
            "TD-DFT (TDA)" => ("B3LYP", Some("TDA=(NStates=4)"), true),
            "TD-DFT (RPA)" => ("B3LYP", Some("TD=(NStates=4)"), true),
            "CIS" => ("RHF", Some("CIS=(NStates=4)"), false),
            "SVWN5" | "PBE" | "BLYP" | "B3LYP" | "PBE0" | "TPSS" | "M06-2X" | "wB97X-D" => {
                (self.method, None, true)
            }
            other => (other, None, false),
        };
        let mut route_parts = vec![format!("#P {method_tok}/{}", self.basis)];
        if let Some(ex) = extra_tok {
            route_parts.push(ex.to_string());
        }
        let ml_opt = self.opt_algorithm.contains("ML");
        match self.job_kind {
            "Opt" => route_parts.push(if ml_opt {
                "Opt=ML".into()
            } else {
                "Opt".into()
            }),
            "Opt=TS" => route_parts.push("Opt=TS".into()),
            "Opt=QST2" => route_parts.push("Opt=QST2".into()),
            "Opt=QST3" => route_parts.push("Opt=QST3".into()),
            "Scan (Relaxed)" => route_parts.push("Scan".into()),
            "IRC" => route_parts.push("IRC".into()),
            "Freq (Raman+Anharm)" => route_parts.push("Freq=(Raman,Anharmonic)".into()),
            "Opt Freq" => {
                route_parts.push(if ml_opt {
                    "Opt=ML".into()
                } else {
                    "Opt".into()
                });
                route_parts.push("Freq".into());
            }
            "SP" | "" => {}
            other => route_parts.push(other.to_string()),
        }
        if self.solvation != "None" {
            route_parts.push(format!(
                "SCRF=({},Solvent={})",
                self.solvation, self.solvent
            ));
        }
        if is_dft && self.grid != "UltraFine" {
            route_parts.push(format!("Int=Grid={}", self.grid));
        }
        if self.scf_tight {
            route_parts.push("SCF=Tight".into());
        }
        if self.nmr {
            route_parts.push("NMR".into());
        }
        match (self.pop_chelpg, self.pop_nbo) {
            (true, true) => route_parts.push("Pop=(CHELPG,NBO)".into()),
            (true, false) => route_parts.push("Pop=CHELPG".into()),
            (false, true) => route_parts.push("Pop=NBO".into()),
            (false, false) => {}
        }

        let mut steps = split_gjf_sections(existing_gjf);
        if let Some(first) = steps.first_mut() {
            first.link0_section = format!(
                "%mem={}\n%nprocshared={}",
                self.mem_spec.trim(),
                self.nproc.max(1)
            );
            first.route_section = route_parts.join(" ");
        }
        reassemble_gjf_sections(&steps)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use basis_sets::load_builtin_basis;
    use input_parser::{parse_gjf, parse_multi_step_gjf};

    #[test]
    fn all_sample_decks_and_route_builder_parse_cleanly() {
        for sample in SAMPLE_DECKS {
            let steps = parse_multi_step_gjf(sample.gjf)
                .unwrap_or_else(|e| panic!("sample '{}' failed parse: {e}", sample.label));
            let deck = &steps[0];
            let basis = load_builtin_basis(&deck.basis_name, &deck.molecule, deck.basis_convention)
                .unwrap_or_else(|e| panic!("sample '{}' failed basis load: {e}", sample.label));
            assert!(basis.n_basis() > 0);
        }

        let rb = RouteBuilderState {
            job_kind: "Opt",
            method: "PBE",
            basis: "def2-SVP",
            dispersion_d3bj: false,
            solvation: "SMD",
            opt_algorithm: "ML-Kriging BFGS (Opt=ML)",
            nmr: false,
            pop_chelpg: true,
            pop_nbo: true,
            ..Default::default()
        };
        let patched = rb.apply_to_gjf(SAMPLE_DECKS[2].gjf);
        let deck = parse_gjf(&patched).expect("route-builder output must parse cleanly");
        assert!(!deck.empirical_dispersion_d3bj);
        assert_eq!(
            deck.opt_algorithm,
            geometry_optimizer::OptAlgorithm::MlKrigingBfgs
        );
        assert!(!deck.nmr);
        assert!(deck.nbo);
        assert_eq!(deck.esp_charges, Some(input_parser::EspChargeKind::ChelpG));
        assert!(deck.pcm.is_some());
        assert!(patched.contains("SCRF=(SMD,"));
    }
}
