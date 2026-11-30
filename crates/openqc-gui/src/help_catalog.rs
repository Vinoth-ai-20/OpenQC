//! Comprehensive context-sensitive brief tooltips, `"More details & tutorial"` interactive
//! hover cards, and built-in educational tutorial browser for every OpenQC-RS UI control.

use eframe::egui::{self, Color32, RichText};

use crate::presets::SAMPLE_DECKS;

/// Every documented control, menu, utility, method, and visualization feature in `openqc-gui`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum HelpTopic {
    NewJob,
    OpenJob,
    ModifyJob,
    Preferences,
    BeginProcessing,
    PauseJob,
    PauseNextLink,
    ResumeJob,
    KillJob,
    EndBatch,
    KillBatch,
    FindOutput,
    Link0Section,
    RouteSection,
    TitleSection,
    ChargeMultiplicity,
    MoleculeSpec,
    AdditionalSteps,
    CheckRoute,
    SetStart,
    JobKind,
    ElectronicMethod,
    BasisSet,
    DispersionD3BJ,
    SolvationScrf,
    DftGrid,
    ScfTight,
    NmrAndPopulation,
    OptAlgorithmMl,
    GpuMandatory,
    CudaBackend,
    GpuBenchmark,
    EditBatchList,
    NewZMat,
    CubeGen,
    CubMan,
    FreqChk,
    FormChk,
    UnFchk,
    ChkChk,
    FormatConverter,
    ExternalViewer,
    Viz3DMolecule,
    Viz3DOptSurface,
    Viz3DIsosurface,
    Viz3DNormalModes,
    Viz3DSpectraAndPath,
    ConvergencePlot,
    OutputLog,
}

/// Rich documentation + tutorial entry attached to a UI control.
#[derive(Debug, Clone, Copy)]
pub struct TopicDoc {
    #[allow(dead_code)]
    pub id: HelpTopic,
    pub title: &'static str,
    pub category: &'static str,
    pub brief: &'static str,
    pub status_hint: &'static str,
    pub details: &'static str,
    pub syntax: &'static str,
    pub tutorial_steps: &'static [&'static str],
    pub example_deck_idx: Option<usize>,
}

pub const ALL_TOPICS: &[HelpTopic] = &[
    HelpTopic::NewJob,
    HelpTopic::OpenJob,
    HelpTopic::ModifyJob,
    HelpTopic::Preferences,
    HelpTopic::BeginProcessing,
    HelpTopic::PauseJob,
    HelpTopic::PauseNextLink,
    HelpTopic::ResumeJob,
    HelpTopic::KillJob,
    HelpTopic::EndBatch,
    HelpTopic::KillBatch,
    HelpTopic::FindOutput,
    HelpTopic::Link0Section,
    HelpTopic::RouteSection,
    HelpTopic::TitleSection,
    HelpTopic::ChargeMultiplicity,
    HelpTopic::MoleculeSpec,
    HelpTopic::AdditionalSteps,
    HelpTopic::CheckRoute,
    HelpTopic::SetStart,
    HelpTopic::JobKind,
    HelpTopic::ElectronicMethod,
    HelpTopic::BasisSet,
    HelpTopic::DispersionD3BJ,
    HelpTopic::SolvationScrf,
    HelpTopic::DftGrid,
    HelpTopic::ScfTight,
    HelpTopic::NmrAndPopulation,
    HelpTopic::OptAlgorithmMl,
    HelpTopic::GpuMandatory,
    HelpTopic::CudaBackend,
    HelpTopic::GpuBenchmark,
    HelpTopic::EditBatchList,
    HelpTopic::NewZMat,
    HelpTopic::CubeGen,
    HelpTopic::CubMan,
    HelpTopic::FreqChk,
    HelpTopic::FormChk,
    HelpTopic::UnFchk,
    HelpTopic::ChkChk,
    HelpTopic::FormatConverter,
    HelpTopic::ExternalViewer,
    HelpTopic::Viz3DMolecule,
    HelpTopic::Viz3DOptSurface,
    HelpTopic::Viz3DIsosurface,
    HelpTopic::Viz3DNormalModes,
    HelpTopic::Viz3DSpectraAndPath,
    HelpTopic::ConvergencePlot,
    HelpTopic::OutputLog,
];

#[must_use]
pub const fn topic_doc(topic: HelpTopic) -> TopicDoc {
    match topic {
        HelpTopic::NewJob => TopicDoc {
            id: HelpTopic::NewJob,
            title: "New Job Entry (Ctrl+N)",
            category: "File & Job Entry",
            brief: "Open a blank structured Job Entry form (% Link0, Route, Title, Charge/Mult, Molecule Spec).",
            status_hint: "Create a new single- or multi-step (--Link1--) calculation input.",
            details: "Mirrors the Gaussian Job Entry workflow in a modern layout: separate fields for Link 0, Route keywords, Title, Charge & Multiplicity, Molecular coordinates, and Additional Steps (--Link1--) stay synchronized with raw .gjf text.",
            syntax: "File -> New (Ctrl+N)",
            tutorial_steps: &[
                "1. Click File -> New (or the New Job icon) to reset the structured Job Entry editor.",
                "2. Enter %mem / %nprocshared in % Section and #P Method/Basis keywords in Route Section.",
                "3. Enter Charge & Multiplicity (e.g. '0 1' for neutral singlet water) and Cartesian coordinates.",
                "4. Click 'Check-Route' to validate basis count and spin parity before clicking 'Exit & Run'.",
            ],
            example_deck_idx: Some(0),
        },
        HelpTopic::OpenJob => TopicDoc {
            id: HelpTopic::OpenJob,
            title: "Open Job / Batch (.gjf, .com, .bcf)",
            category: "File & Job Entry",
            brief: "Load an existing Gaussian-compatible .gjf/.com input deck or .bcf batch list from disk.",
            status_hint: "Open an existing input deck (.gjf/.com) or batch control file (.bcf).",
            details: "Supports Cartesian .gjf/.com decks (including comma-separated routes and --Link1-- chained steps) as well as multi-job .bcf batch queue files.",
            syntax: "File -> Open... (Ctrl+O)",
            tutorial_steps: &[
                "1. Click Open... (Ctrl+O) and pick any .gjf, .com, or .bcf file.",
                "2. Inspect the parsed Link 0, Route, and Geometry in Job Entry or Raw .gjf.",
                "3. If your file uses a Z-matrix, convert it cleanly using Utilities -> NewZMat.",
            ],
            example_deck_idx: Some(2),
        },
        HelpTopic::ModifyJob => TopicDoc {
            id: HelpTopic::ModifyJob,
            title: "Modify Existing Job (Ctrl+M)",
            category: "File & Job Entry",
            brief: "Open the Existing File Job Edit view to tweak routes, coordinates, or --Link1-- steps.",
            status_hint: "Modify the active job's route, coordinates, or multi-step pipeline.",
            details: "Provides the Gaussian 'Existing File Job Edit' workflow with Load, Save, Save As, External Editor, Clear Form, Check-Route, Set-Start, and Exit & Run.",
            syntax: "File -> Modify... (Ctrl+M)",
            tutorial_steps: &[
                "1. Open the Job Entry / Modify tab.",
                "2. Adjust any section (%mem, #P Route, Geometry) or add a Step 2 via Additional Steps.",
                "3. Click 'Save Job' or 'Exit & Run' to queue and execute immediately.",
            ],
            example_deck_idx: Some(1),
        },
        HelpTopic::Preferences => TopicDoc {
            id: HelpTopic::Preferences,
            title: "Preferences (Ctrl+P)",
            category: "Configuration & Paths",
            brief: "Configure Scratch/Output/Input paths, external ASCII/PDB viewer, GPU Mandatory policy, and default Route.",
            status_hint: "Edit default directories, GPU execution rules, display options, and route presets.",
            details: "Replicates all 5 Gaussian Preferences categories (Paths, Display, Edit, Process, Route) plus OpenQC-RS Mandatory GPU settings (CUDA device ordinal & startup pre-warming).",
            syntax: "File -> Preferences (Ctrl+P)",
            tutorial_steps: &[
                "1. Open File -> Preferences.",
                "2. Under 'Paths', set your Output/Scratch folder and External Viewer (e.g. molecular-workbench).",
                "3. Under 'Process', verify 'GPU Mandatory (CUDA FP64)' is checked so jobs enforce GPU execution.",
            ],
            example_deck_idx: None,
        },
        HelpTopic::BeginProcessing => TopicDoc {
            id: HelpTopic::BeginProcessing,
            title: "Begin Processing (Ctrl+R)",
            category: "Execution Control",
            brief: "Validate and start the active job (or pending Batch Queue) on the selected GPU/CPU backend.",
            status_hint: "Begin processing the active input deck or start the queued batch list.",
            details: "Validates route syntax, basis set availability, spin parity, and GPU availability (when GPU Mandatory is enabled), then streams real-time SCF cycles, Opt steps, and GPU telemetry.",
            syntax: "Process -> Begin Processing (Ctrl+R)",
            tutorial_steps: &[
                "1. Ensure Check-Route shows 'Valid'.",
                "2. Click 'Begin Processing' (or the Play toolbar button).",
                "3. Watch real-time SCF convergence in Processing Output and inspect 3D results upon completion.",
            ],
            example_deck_idx: Some(0),
        },
        HelpTopic::PauseJob => TopicDoc {
            id: HelpTopic::PauseJob,
            title: "Pause Active Job",
            category: "Execution Control",
            brief: "Pause the running SCF/Opt worker at the next safe checkpoint boundary until Resume is clicked.",
            status_hint: "Pause the active calculation safely without discarding progress.",
            details: "Sets a cooperative atomic pause barrier checked inside SCF cycles, geometry optimization steps, and Hessian displacements. GPU/CPU memory stays intact until Resume or Kill.",
            syntax: "Process -> Pause",
            tutorial_steps: &[
                "1. While a multi-step Opt+Freq or --Link1-- job runs, click Pause.",
                "2. Status updates to 'Paused'. Inspect intermediate output lines or plot.",
                "3. Click Resume to continue from the exact paused cycle.",
            ],
            example_deck_idx: Some(1),
        },
        HelpTopic::PauseNextLink => TopicDoc {
            id: HelpTopic::PauseNextLink,
            title: "Pause @Next Link / Step",
            category: "Execution Control",
            brief: "Finish the current SCF/Opt or --Link1-- step cleanly, then pause before starting the next step.",
            status_hint: "Pause automatically upon reaching the next optimization or --Link1-- boundary.",
            details: "Mirrors Gaussian's 'Pause @Next Link': lets the active single-point or geometry step complete cleanly before halting execution at the next step boundary.",
            syntax: "Process -> Pause @Next Link",
            tutorial_steps: &[
                "1. Start a multi-step --Link1-- job (e.g., Opt=ML -> Freq).",
                "2. Click 'Pause @Next Link' during Step 1.",
                "3. The engine completes Step 1 and pauses right before Step 2 begins.",
            ],
            example_deck_idx: Some(1),
        },
        HelpTopic::ResumeJob => TopicDoc {
            id: HelpTopic::ResumeJob,
            title: "Resume Job",
            category: "Execution Control",
            brief: "Release a paused calculation (or Pause @Next Link hold) and continue streaming output.",
            status_hint: "Resume the paused OpenQC-RS calculation.",
            details: "Clears both Pause and Pause @Next Link barriers and wakes the worker thread immediately.",
            syntax: "Process -> Resume",
            tutorial_steps: &[
                "1. After pausing with Pause or Pause @Next Link, click Resume.",
                "2. Real-time SCF/Opt streaming immediately continues.",
            ],
            example_deck_idx: None,
        },
        HelpTopic::KillJob => TopicDoc {
            id: HelpTopic::KillJob,
            title: "Kill Active Job (Ctrl+K)",
            category: "Execution Control",
            brief: "Immediately abort the currently running calculation (and release any pause lock).",
            status_hint: "Terminate the active job immediately.",
            details: "Triggers the cooperative atomic kill flag; any active job cleanly halts at its inner cycle check and marks the job Cancelled.",
            syntax: "Process -> Kill Job (Ctrl+K)",
            tutorial_steps: &[
                "1. Click Kill Job (Stop square button) to cancel an unwanted SCF/Opt run.",
                "2. Partial output remains visible in the Output pane for diagnostics.",
            ],
            example_deck_idx: None,
        },
        HelpTopic::EndBatch => TopicDoc {
            id: HelpTopic::EndBatch,
            title: "End Batch After Current Job",
            category: "Execution Control",
            brief: "Allow the current active job to finish normally, then stop advancing through remaining batch items.",
            status_hint: "Stop batch queue progression cleanly after the active job finishes.",
            details: "Equivalent to Gaussian 'End Batch': prevents the next Pending item in Edit Batch List from launching once the current calculation completes.",
            syntax: "Process -> End Batch",
            tutorial_steps: &[
                "1. Queue multiple jobs and click 'Run All Pending'.",
                "2. Click 'End Batch' if you want the active job to finish without starting the rest.",
            ],
            example_deck_idx: None,
        },
        HelpTopic::KillBatch => TopicDoc {
            id: HelpTopic::KillBatch,
            title: "Kill Batch",
            category: "Execution Control",
            brief: "Disable batch auto-advance AND kill the currently running job immediately.",
            status_hint: "Abort the active job and stop the entire batch queue.",
            details: "Stops both the batch scheduler loop and the active worker thread cleanly.",
            syntax: "Process -> Kill Batch",
            tutorial_steps: &[
                "1. Click Process -> Kill Batch to halt everything in the batch pipeline immediately.",
            ],
            example_deck_idx: None,
        },
        HelpTopic::FindOutput => TopicDoc {
            id: HelpTopic::FindOutput,
            title: "Find in Processing Output",
            category: "Output & Inspection",
            brief: "Search the live .log / Processing Output buffer for SCF energies, frequencies, dipole, or forces.",
            status_hint: "Search lines inside the calculation output log.",
            details: "Filters and highlights matching text inside the Processing Output stream (such as 'SCF Done:', 'Harmonic frequencies', or 'Mulliken charges').",
            syntax: "Toolbar Magnifying Glass -> Search query",
            tutorial_steps: &[
                "1. Type a keyword (e.g. 'SCF Done' or 'Frequencies') in the search box above Output.",
                "2. Click Next/Filter to jump straight to key thermodynamic or orbital blocks.",
            ],
            example_deck_idx: None,
        },
        HelpTopic::Link0Section => TopicDoc {
            id: HelpTopic::Link0Section,
            title: "Link 0 (% Section)",
            category: "Job Entry Sections",
            brief: "Specify memory (%mem), CPU threads (%nprocshared), and checkpoint names (%chk / %oldchk).",
            status_hint: "Resource and checkpoint directives starting with '%'.",
            details: "Link 0 directives configure runtime limits and file links prior to electronic structure evaluation. OpenQC-RS parses %mem, %nprocshared, %chk, %oldchk, and %nosave cleanly.",
            syntax: "%mem=2GB\n%nprocshared=4\n%chk=water.chk",
            tutorial_steps: &[
                "1. Always place % lines before the # route line.",
                "2. Use %chk=name.chk when chaining a second --Link1-- step with Geom=AllCheck.",
            ],
            example_deck_idx: Some(1),
        },
        HelpTopic::RouteSection => TopicDoc {
            id: HelpTopic::RouteSection,
            title: "Route Section (# / #P)",
            category: "Job Entry Sections",
            brief: "Define quantum chemistry method, basis set, job type, solvation, dispersion, and convergence options.",
            status_hint: "Calculation route line starting with '#', '#P', '#T', or '#N'.",
            details: "Supports space- or comma-delimited Gaussian keywords: Method/Basis (e.g. B3LYP/6-31G(d)), Opt/Opt=ML/Opt=Tight, Freq, Force, EmpiricalDispersion=GD3BJ, SCRF=(CPCM,Solvent=Water), TD=(NStates=4), SCF=Tight.",
            syntax: "#P B3LYP/6-31G(d) EmpiricalDispersion=GD3BJ Opt=ML Freq",
            tutorial_steps: &[
                "1. Start with '#P' for full orbital/population output.",
                "2. Write Method/Basis, followed by Job Type (SP, Force, Opt, Opt=ML, Freq).",
                "3. Use the Route Builder controls on the left to update the Route Section automatically.",
            ],
            example_deck_idx: Some(0),
        },
        HelpTopic::TitleSection => TopicDoc {
            id: HelpTopic::TitleSection,
            title: "Title Section",
            category: "Job Entry Sections",
            brief: "Human-readable calculation description stored inside .log and .fchk headers.",
            status_hint: "Descriptive title line (separated from Route and Charge/Mult by blank lines).",
            details: "Gaussian formats require a blank line after the Route Section, a 1+ line Title, and another blank line before Charge & Multiplicity.",
            syntax: "Water B3LYP-D3BJ Optimization",
            tutorial_steps: &[
                "1. Enter a clear title describing molecule, level of theory, and purpose.",
            ],
            example_deck_idx: Some(0),
        },
        HelpTopic::ChargeMultiplicity => TopicDoc {
            id: HelpTopic::ChargeMultiplicity,
            title: "Charge & Spin Multiplicity",
            category: "Job Entry Sections",
            brief: "Two integers: net molecular charge q and spin multiplicity (2S + 1).",
            status_hint: "Format: '<charge> <multiplicity>' (e.g. '0 1' singlet, '0 3' triplet).",
            details: "OpenQC-RS checks spin parity strictly: (sum(Z_A) - charge) must have the same odd/even parity as (multiplicity - 1). For triplet O2 (16 e-, S=1), use '0 3'.",
            syntax: "0 1   (neutral closed-shell singlet)\n0 3   (neutral triplet)\n1 2   (monocation doublet)",
            tutorial_steps: &[
                "1. Enter '0 1' for closed-shell neutral molecules like H2O or NH3.",
                "2. Enter '0 3' for triplet O2 and choose UHF or ROHF.",
            ],
            example_deck_idx: Some(4),
        },
        HelpTopic::MoleculeSpec => TopicDoc {
            id: HelpTopic::MoleculeSpec,
            title: "Molecule Specification",
            category: "Job Entry Sections",
            brief: "Cartesian atomic coordinates in Angstroms: '<Element> <X> <Y> <Z>' (optional '-1' freeze flag).",
            status_hint: "Cartesian coordinates (Angstroms). Use Utilities -> NewZMat for Z-matrix input.",
            details: "Each line specifies element symbol and Cartesian (x, y, z) in Angstroms. To convert internal bond/angle/dihedral Z-matrices or XYZ/PDB files, use Utilities -> NewZMat.",
            syntax: "O   0.000000   0.000000   0.117300\nH   0.000000   0.757200  -0.469200",
            tutorial_steps: &[
                "1. Enter one atom per line in Angstroms.",
                "2. Check Check-Route after editing to confirm no overlapping atoms.",
            ],
            example_deck_idx: Some(2),
        },
        HelpTopic::AdditionalSteps => TopicDoc {
            id: HelpTopic::AdditionalSteps,
            title: "Additional Steps (--Link1--)",
            category: "Job Entry Sections",
            brief: "Chain multiple sequential jobs (e.g., Opt -> Freq) separated by --Link1-- in a single deck.",
            status_hint: "Add, remove, or navigate chained --Link1-- calculation steps.",
            details: "Each Additional Step executes sequentially after the previous step completes. Using 'Geom=AllCheck Guess=Read' in Step 2 automatically passes Step 1's optimized equilibrium geometry forward.",
            syntax: "--Link1--\n%chk=water.chk\n#P B3LYP/6-31G(d) Freq Geom=AllCheck Guess=Read",
            tutorial_steps: &[
                "1. Load 'H2O — ML-Kriging Opt=ML -> Freq (--Link1--)' or click '+ Add Step' in Job Entry.",
                "2. Configure Step 1 as an Opt job and Step 2 with Freq Geom=AllCheck.",
                "3. Run the deck; Pause @Next Link can pause cleanly between Step 1 and Step 2.",
            ],
            example_deck_idx: Some(1),
        },
        HelpTopic::CheckRoute => TopicDoc {
            id: HelpTopic::CheckRoute,
            title: "Check-Route Validator",
            category: "Job Entry Actions",
            brief: "Run strict syntax, spin-parity, basis-coverage, and GPU readiness checks without running SCF.",
            status_hint: "Validate all --Link1-- steps, route keywords, and basis function counts.",
            details: "Equivalent to Gaussian's 'Check-Route': catches unsupported keywords, charge/spin parity mismatches, missing elements, or conflicting gradient jobs before spending compute time.",
            syntax: "Check-Route button (✓)",
            tutorial_steps: &[
                "1. Click Check-Route after any manual .gjf edit.",
                "2. Confirm green status showing basis size (e.g. '19 AOs') and step count.",
            ],
            example_deck_idx: None,
        },
        HelpTopic::SetStart => TopicDoc {
            id: HelpTopic::SetStart,
            title: "Set-Start (Starting Step / Batch Offset)",
            category: "Job Entry & Batch",
            brief: "Choose which 1-based --Link1-- step or batch entry begins execution.",
            status_hint: "Set the starting step index for multi-step --Link1-- or batch runs.",
            details: "Allows skipping already-completed initial steps in a multi-step --Link1-- deck or starting midway through a Batch Queue.",
            syntax: "Set-Start selector (1..N)",
            tutorial_steps: &[
                "1. Load a 2-step --Link1-- deck.",
                "2. Adjust 'Start Step' to 2 if you only wish to execute Step 2.",
            ],
            example_deck_idx: Some(1),
        },
        HelpTopic::JobKind => TopicDoc {
            id: HelpTopic::JobKind,
            title: "Job Type (SP / Force / Opt / TS / Scan / IRC / Freq)",
            category: "Route Builder",
            brief: "Select Single Point, Analytical Forces, Geometry Opt, TS/QST2/QST3 Saddle Opt, Relaxed Scan, IRC, or Harmonic/Raman/VPT2 Freq.",
            status_hint: "Select calculation task: SP, Force, Opt, Opt=TS/QST2/QST3, Scan, IRC, or Freq.",
            details: "SP computes electronic wavefunction; Force computes analytical gradients; Opt minimizes energy (with Redundant Internals / ModRedundant); Opt=(TS,QST2,QST3) locates first-order saddle points; Scan steps coordinates; IRC follows Gonzalez-Schlegel mass-weighted reaction paths; Freq computes IR, Raman, and VPT2 anharmonic spectra.",
            syntax: "SP | Force | Opt | Opt=TS | Opt=QST2 | Opt=QST3 | Scan | IRC | Freq=(Raman,Anharmonic)",
            tutorial_steps: &[
                "1. Always optimize geometry ('Opt' or 'Opt Freq') before interpreting harmonic frequencies — frequencies are only stationary at minima or saddle points.",
                "2. For reaction paths: run Opt=TS (or QST2/QST3) to verify 1 imaginary frequency, then launch IRC.",
            ],
            example_deck_idx: Some(0),
        },
        HelpTopic::ElectronicMethod => TopicDoc {
            id: HelpTopic::ElectronicMethod,
            title: "Electronic Structure Method",
            category: "Route Builder",
            brief: "Choose HF (RHF/UHF/ROHF), DFT (LDA/GGA/Hybrid/TPSS/M06-2X/wB97X-D), MP2/UMP2, CCSD/CCSD(T), CASSCF, CIS, or TD-DFT.",
            status_hint: "Wavefunction, Kohn-Sham meta-GGA/RSH DFT, Coupled-Cluster, or Multireference level.",
            details: "OpenQC-RS implements RHF/UHF/ROHF, SVWN5, PBE, BLYP, B3LYP, PBE0, meta-GGAs (TPSS, M06-2X), range-separated hybrid wB97X-D, MP2 (energy+analytical gradients), UMP2, spin-orbital CCSD / CCSD(T), exact CASCI/CASSCF, CIS, and TD-DFT.",
            syntax: "B3LYP | TPSS | M06-2X | wB97X-D | MP2 | UMP2 | CCSD(T) | CASSCF(4,4) | TD=(NStates=4)",
            tutorial_steps: &[
                "1. For equilibrium geometries and thermochemistry, 'wB97X-D', 'M06-2X', or 'B3LYP' + 'GD3BJ' excel.",
                "2. For benchmark correlation energies, select 'CCSD(T)' or 'UMP2' (open-shell); for bond dissociation use 'CASSCF(4,4)'.",
                "3. For UV-Vis vertical excitation energies, choose 'TD-DFT (RPA)' or 'CIS'.",
            ],
            example_deck_idx: Some(5),
        },
        HelpTopic::BasisSet => TopicDoc {
            id: HelpTopic::BasisSet,
            title: "Gaussian Basis Set & ECPs (Gen / GenECP / LANL2DZ)",
            category: "Route Builder",
            brief: "Select bundled BSE basis sets (STO-3G..def2-SVP), LANL2DZ ECPs across the periodic table, or custom Gen/GenECP blocks.",
            status_hint: "Gaussian-type atomic orbital basis sets (expanded periodic table + ECPs).",
            details: "Uses official MolSSI Basis Set Exchange contractions (expanded periodic table beyond F) plus Hay-Wadt LANL2DZ and Stuttgart/Dresden ECPs, or custom Gaussian-format 'Gen' / 'GenECP' basis & pseudopotential sections.",
            syntax: "Method/6-31G(d) | Method/def2-SVP | Method/LANL2DZ | Method/GenECP",
            tutorial_steps: &[
                "1. Use 'STO-3G' for rapid prototyping or '6-31G(d)' / 'def2-SVP' for production DFT and MP2.",
                "2. For heavy elements (Rb-Rn or transition metals), use 'LANL2DZ', 'def2-SVP', or custom 'GenECP'.",
            ],
            example_deck_idx: Some(2),
        },
        HelpTopic::DispersionD3BJ => TopicDoc {
            id: HelpTopic::DispersionD3BJ,
            title: "Grimme D3(BJ) Empirical Dispersion",
            category: "Route Builder",
            brief: "Add Becke-Johnson damped London dispersion energy + analytical gradient correction (DFT-D3BJ).",
            status_hint: "Include clean-room Grimme D3(BJ) dispersion & exact CN-chain-rule gradient.",
            details: "Captures non-covalent van der Waals / pi-stacking interactions missing in standard B3LYP/PBE/BLYP functionals, including exact coordination-number derivative forces during Opt and Freq.",
            syntax: "EmpiricalDispersion=GD3BJ  (or B3LYP-D3BJ)",
            tutorial_steps: &[
                "1. Toggle 'D3(BJ) Dispersion' ON whenever running B3LYP, PBE, BLYP, or PBE0.",
            ],
            example_deck_idx: Some(0),
        },
        HelpTopic::SolvationScrf => TopicDoc {
            id: HelpTopic::SolvationScrf,
            title: "Implicit Continuum Solvation (SCRF / SMD)",
            category: "Route Builder",
            brief: "Model bulk electrostatics & SMD non-electrostatic cavitation/dispersion solvation (CPCM, IEFPCM, COSMO, SMD).",
            status_hint: "Self-Consistent Reaction Field electrostatics + SMD G_CDS cavity-dispersion-solvent terms.",
            details: "Builds a smooth SwiG boundary element cavity with Bondi/SMD intrinsic Coulomb radii and solves induced surface charges self-consistently in SCF; SCRF=SMD adds analytical cavitation-dispersion-solvent structure (G_CDS) energy and forces across 14 parameterized solvents.",
            syntax: "SCRF=(SMD,Solvent=Water) | SCRF=(CPCM,Solvent=DMSO) | SCRF=(IEFPCM,Eps=78.3553)",
            tutorial_steps: &[
                "1. Set Solvation to 'SMD' (recommended for delta G_solv) or 'CPCM'/'IEFPCM' and pick Solvent (e.g. Water).",
                "2. Run SP, Opt, or NMR to inspect solvent polarization and G_CDS contributions.",
            ],
            example_deck_idx: Some(3),
        },
        HelpTopic::DftGrid => TopicDoc {
            id: HelpTopic::DftGrid,
            title: "DFT Numerical Quadrature Grid",
            category: "Route Builder",
            brief: "Control radial/angular Lebedev quadrature density (Coarse, Medium, Fine, UltraFine 99,590).",
            status_hint: "Becke Voronoi + Treutler-Ahlrichs M4 radial + Lebedev spherical quadrature.",
            details: "UltraFine (99 radial shells x 590 angular points per atom) matches Gaussian 16's default grid and eliminates spurious grid noise in forces and frequencies. OpenQC-RS pre-batches active grid AOs onto GPU/parallel CPU!",
            syntax: "Int=Grid=UltraFine",
            tutorial_steps: &[
                "1. Keep 'UltraFine' for final Opt and Freq calculations.",
                "2. Pick 'Fine' or 'Medium' when rapidly prototyping larger molecules.",
            ],
            example_deck_idx: None,
        },
        HelpTopic::ScfTight => TopicDoc {
            id: HelpTopic::ScfTight,
            title: "SCF=Tight Convergence",
            category: "Route Builder",
            brief: "Tighten SCF energy tolerance to 1e-10 Eh and RMS density change to 1e-9.",
            status_hint: "Enforce strict Pulay DIIS convergence for high-precision gradients and frequencies.",
            details: "Tight SCF thresholds are strongly recommended for numerical/semi-numerical Hessians (Freq) and excited-state response calculations.",
            syntax: "SCF=Tight  or  SCF=(Conver=9,MaxCycle=128)",
            tutorial_steps: &[
                "1. Enable SCF=Tight before running Freq or Tight Opt jobs.",
            ],
            example_deck_idx: None,
        },
        HelpTopic::NmrAndPopulation => TopicDoc {
            id: HelpTopic::NmrAndPopulation,
            title: "NMR Shielding, CHELPG ESP Charges & NBO Analysis",
            category: "Route Builder",
            brief: "Compute magnetic NMR chemical shieldings, ESP-fitted partial charges (CHELPG/MK), and NAO/NBO bond orders.",
            status_hint: "Toggle NMR, Pop=CHELPG, and Pop=NBO molecular properties in the Route Section.",
            details: "NMR solves imaginary CPHF magnetic response with diamagnetic+paramagnetic Hermite integrals; Pop=CHELPG / Pop=MK fits atom-centered charges to reproduce the molecular electrostatic potential under total-charge constraint; Pop=NBO builds Natural Atomic Orbitals (NAOs), Wiberg bond indices, and Lewis lone-pair/bonding occupancies.",
            syntax: "#P M06-2X/6-31G(d) NMR Pop=(CHELPG,NBO)",
            tutorial_steps: &[
                "1. Check NMR, Pop=CHELPG, or Pop=NBO in Route Builder (or load the M06-2X Water sample deck).",
                "2. Inspect the Processing Output log and the 'Spectra & Reaction Path' tab for shieldings & charges.",
            ],
            example_deck_idx: None,
        },
        HelpTopic::OptAlgorithmMl => TopicDoc {
            id: HelpTopic::OptAlgorithmMl,
            title: "ML-Assisted Geometry Optimization (Opt=ML)",
            category: "ML Optimization & Future Paths",
            brief: "Use an online Gradient-Enhanced Kriging (RBF Gaussian Process) surrogate PES to guide BFGS steps.",
            status_hint: "ML surrogate learns local curvature online while converging to exact ab initio forces.",
            details: "Trains an online RBF Kriging surrogate over visited (R, E, g) points along the optimization trajectory, blends curvature-aware surrogate trial steps inside the trust region, and always verifies with exact HF/DFT forces. Future Phase 9+ architecture includes ONNX/Burn MLIP pre-optimizers (ANI/MACE) via MlPotentialProvider.",
            syntax: "#P B3LYP/6-31G(d) Opt=ML",
            tutorial_steps: &[
                "1. Select 'ML-Kriging BFGS (Opt=ML)' in Route Builder or load the '--Link1-- ML' sample deck.",
                "2. Notice '#P ... Opt=ML' in the Route Section.",
                "3. Run and inspect the 3D Optimization Surface tab to view the converged trajectory!",
            ],
            example_deck_idx: Some(1),
        },
        HelpTopic::GpuMandatory => TopicDoc {
            id: HelpTopic::GpuMandatory,
            title: "GPU Mandatory Policy",
            category: "GPU Acceleration",
            brief: "Require a live FP64-capable NVIDIA CUDA GPU; fail fast rather than silently falling back to CPU.",
            status_hint: "Enforce mandatory GPU execution (NVIDIA CUDA PTX 7.0 IEEE-754 FP64).",
            details: "When enabled (default when CUDA hardware is present), OpenQC-RS initializes the GPU context via nvcuda.dll / libcuda.so.1, executes matrix & DFT quadrature contractions on GPU via PTX 7.0 FP64 kernels, and refuses silent CPU fallback.",
            syntax: "openqc run job.gjf --backend cuda-required",
            tutorial_steps: &[
                "1. Open Hardware Backends tab or File -> Preferences -> Process.",
                "2. Keep 'GPU Mandatory (CUDA FP64)' enabled to guarantee CUDA dispatch and live GPU telemetry.",
            ],
            example_deck_idx: None,
        },
        HelpTopic::CudaBackend => TopicDoc {
            id: HelpTopic::CudaBackend,
            title: "CUDA Compute Backend Selector",
            category: "GPU Acceleration",
            brief: "Select CUDA Mandatory, CUDA, Auto, or CPU Reference execution backend.",
            status_hint: "Choose compute backend policy for SCF matrix ops and batched DFT quadrature.",
            details: "OpenQC-RS compiles IEEE-754 FP64 PTX 7.0 kernels (dgemm_tiled16_f64, dgemm_at_b_tiled16_f64, row_dot_f64) natively through the NVIDIA driver without requiring nvcc or CMake, using a persistent VRAM buffer pool.",
            syntax: "--backend cuda-required | cuda | auto | cpu",
            tutorial_steps: &[
                "1. Verify your CUDA GPU and SMs appear in the Hardware Backends tab.",
                "2. Click 'Run 512x512 FP64 Benchmark' to verify 0.000e0 CPU-vs-GPU numerical parity.",
            ],
            example_deck_idx: None,
        },
        HelpTopic::GpuBenchmark => TopicDoc {
            id: HelpTopic::GpuBenchmark,
            title: "CPU vs CUDA FP64 Benchmark",
            category: "GPU Acceleration",
            brief: "Measure live CPU faer AVX2 vs NVIDIA CUDA PTX 7.0 FP64 DGEMM speed and elementwise parity.",
            status_hint: "Run 512x512 IEEE-754 FP64 matrix multiplication parity benchmark.",
            details: "Computes A*B on both CPU and CUDA GPU, compares elementwise error (typically 0.000e0), and prints exact wall-clock latency + kernel telemetry.",
            syntax: "openqc benchmark --size 512",
            tutorial_steps: &[
                "1. Open the Hardware Backends tab and click the benchmark button.",
                "2. Confirm max|C_gpu - C_cpu| < 1e-12 and review kernel launch telemetry.",
            ],
            example_deck_idx: None,
        },
        HelpTopic::EditBatchList => TopicDoc {
            id: HelpTopic::EditBatchList,
            title: "Edit Batch List (.bcf Queue)",
            category: "Utilities (G09W Workflow)",
            brief: "Manage multi-job calculation queues: Add, Reorder, Delete, Set-Start, Load/Save .bcf, Run Pending.",
            status_hint: "Modify current batch list data: Edit, add, delete, reorder, and set starting point.",
            details: "Replicates Gaussian's 'Edit Batch List' dialog cleanly: queue multiple .gjf decks, reorder execution priority, set which job begins first (Set-Start), and save/load batch lists.",
            syntax: "Utilities -> Edit Batch List",
            tutorial_steps: &[
                "1. Queue 2+ sample decks using 'Add to Batch'.",
                "2. Open Utilities -> Edit Batch List (or Batch Queue tab) to reorder or mark Start Index.",
                "3. Click 'Run Batch' to process sequentially with live status updates.",
            ],
            example_deck_idx: None,
        },
        HelpTopic::NewZMat => TopicDoc {
            id: HelpTopic::NewZMat,
            title: "NewZMat (Coordinate & Z-Matrix Converter)",
            category: "Utilities (G09W Workflow)",
            brief: "Convert molecular geometries cleanly between Internal Z-Matrix, Cartesian .gjf, .xyz, and .pdb.",
            status_hint: "Interconvert Z-matrix internal coordinates, Cartesian XYZ, and PDB formats.",
            details: "Gaussian calculation routes require unambiguous Cartesian or internal coordinates. NewZMat builds clean bond/angle/dihedral Z-matrices from Cartesian coordinates OR expands Gaussian variable Z-matrices into exact Cartesian atoms ready for SCF!",
            syntax: "Utilities -> NewZMat",
            tutorial_steps: &[
                "1. Open Utilities -> NewZMat and click 'Import from Active Job'.",
                "2. Click 'Cartesian -> Z-Matrix' to generate internal r/angle/dihedral coordinates.",
                "3. Edit a bond length variable and click 'Z-Matrix -> Cartesian -> Send to Editor'!",
            ],
            example_deck_idx: Some(2),
        },
        HelpTopic::CubeGen => TopicDoc {
            id: HelpTopic::CubeGen,
            title: "CubeGen (Volumetric Grid Generator)",
            category: "Utilities (G09W Workflow)",
            brief: "Evaluate Total Density, Spin Density, Electrostatic Potential (ESP), HOMO, LUMO, or MO # onto a 3D .cub grid.",
            status_hint: "Generate volumetric Gaussian .cub files and 3D isosurface clouds from .ochk.",
            details: "Evaluates 3D scalar fields on Coarse (0.35 a0), Medium (0.20 a0), or Fine (0.12 a0) Bohr grids using parallel AO evaluation and analytical Hermite integrals for ESP (Potential=SCF). Output renders directly in 3D Isosurface view!",
            syntax: "openqc cube --ochk job.ochk --kind esp|density|homo --out field.cub",
            tutorial_steps: &[
                "1. Run any job (e.g. H2O RHF or B3LYP) so an Active .ochk checkpoint exists.",
                "2. Open Utilities -> CubeGen, select 'Electrostatic Potential (ESP)' or 'HOMO'.",
                "3. Click 'Preview in 3D Visualizer' or 'Save .cub File...'!",
            ],
            example_deck_idx: Some(2),
        },
        HelpTopic::CubMan => TopicDoc {
            id: HelpTopic::CubMan,
            title: "CubMan (Cube Manipulation)",
            category: "Utilities (G09W Workflow)",
            brief: "Inspect .cub statistics (min/max/integral/RMS) or compute Add, Subtract (difference density), Scale, Square.",
            status_hint: "Perform arithmetic operations and volumetric integration on .cub files.",
            details: "Replicates Gaussian's cubman CLI utility visually: compute electron density differences (Cube A - Cube B), orbital densities (Square MO), rescaling, and volumetric integrals.",
            syntax: "Utilities -> CubMan",
            tutorial_steps: &[
                "1. Load two matching-grid .cub files (e.g. Excited vs Ground Density, or Solvated vs Gas-phase).",
                "2. Select 'Subtract (A - B)' and click Compute & Preview in 3D.",
            ],
            example_deck_idx: None,
        },
        HelpTopic::FreqChk => TopicDoc {
            id: HelpTopic::FreqChk,
            title: "FreqChk (Thermochemistry & Isotopologues)",
            category: "Utilities (G09W Workflow)",
            brief: "Re-diagonalize saved Hessians at custom T (K), P (atm), frequency scale factors, and isotope masses (e.g. D2O).",
            status_hint: "Recompute vibrational frequencies and RRHO thermochemistry from .ochk or .fchk.",
            details: "Reads the saved Cartesian Force Constants matrix from .ochk or .fchk without re-running quantum SCF calculations, performs mass-weighted Eckart projection, and updates IR frequencies, ZPE, H, S, and Gibbs free energy G.",
            syntax: "Utilities -> FreqChk",
            tutorial_steps: &[
                "1. Run an Opt+Freq or Freq job on H2O.",
                "2. Open Utilities -> FreqChk -> 'Load Active Checkpoint'.",
                "3. Change H masses to Deuterium (2.014102 amu) or T = 373.15 K and click 'Recompute Frequencies'!",
            ],
            example_deck_idx: Some(0),
        },
        HelpTopic::FormChk => TopicDoc {
            id: HelpTopic::FormChk,
            title: "FormChk (.ochk -> .fchk Converter)",
            category: "Utilities (G09W Workflow)",
            brief: "Export portable Gaussian ASCII Formatted Checkpoints (.fchk) from native .ochk files.",
            status_hint: "Convert lossless OpenQC-RS .ochk checkpoint into standard .fchk format.",
            details: "Produces strict column-43 Gaussian .fchk files including Pure/Cartesian shell flags, AO coefficients permuted to Gaussian convention, Spin SCF Density, Cartesian Gradients, and Hessians (Vib-E2/Vib-Modes).",
            syntax: "Utilities -> FormChk",
            tutorial_steps: &[
                "1. Open Utilities -> FormChk and pick an .ochk file (or use active job).",
                "2. Save as .fchk to open in GaussView-OSS or GaussView 6.",
            ],
            example_deck_idx: None,
        },
        HelpTopic::UnFchk => TopicDoc {
            id: HelpTopic::UnFchk,
            title: "UnFchk / .fchk Inspector",
            category: "Utilities (G09W Workflow)",
            brief: "Parse and validate external .fchk formatted checkpoints (geometry, MO energies, gradients, Hessians).",
            status_hint: "Inspect and extract structure/Hessian data from an existing .fchk file.",
            details: "Reads standard .fchk records, validates matrix sizes, extracts Cartesian coordinates to send to the Job Editor, and passes Hessians straight into FreqChk.",
            syntax: "Utilities -> UnFchk",
            tutorial_steps: &[
                "1. Pick any .fchk file via Utilities -> UnFchk to inspect energies, shells, and extract coordinates.",
            ],
            example_deck_idx: None,
        },
        HelpTopic::ChkChk => TopicDoc {
            id: HelpTopic::ChkChk,
            title: "ChkChk (Checkpoint Summary)",
            category: "Utilities (G09W Workflow)",
            brief: "Display method, basis, charge/spin, atom count, basis size, and energy stored in .ochk or .fchk.",
            status_hint: "Quick-inspect header metadata and convergence state of checkpoint files.",
            details: "Mirrors Gaussian's chkchk utility for quick pre-flight checks on saved checkpoints before CubeGen or FreqChk.",
            syntax: "Utilities -> ChkChk",
            tutorial_steps: &[
                "1. Open Utilities -> ChkChk to summarize your active .ochk or browse any .fchk file.",
            ],
            example_deck_idx: None,
        },
        HelpTopic::FormatConverter => TopicDoc {
            id: HelpTopic::FormatConverter,
            title: "C8609 / Geometry Format Converter",
            category: "Utilities (G09W Workflow)",
            brief: "Convert structures cleanly between .gjf, .xyz, .pdb, and .fchk/.ochk coordinates.",
            status_hint: "Convert coordinates and checkpoint metadata between open interchange formats.",
            details: "Inspired by G09W's C8609 conversion menu entry: provides clean interchange between .gjf, .xyz, .pdb, and OpenQC-RS checkpoints.",
            syntax: "Utilities -> C8609 / Converter",
            tutorial_steps: &[
                "1. Export any computed or optimized geometry as .xyz or .pdb for external visualization.",
            ],
            example_deck_idx: None,
        },
        HelpTopic::ExternalViewer => TopicDoc {
            id: HelpTopic::ExternalViewer,
            title: "External Molecular-Workbench / PDB Viewer",
            category: "Utilities & View",
            brief: "Launch Molecular-Workbench (GaussView-OSS) or your configured PDB viewer on the current output.",
            status_hint: "Open active .fchk / .log / .pdb results in Molecular-Workbench.",
            details: "Automatically discovers target/release/molecular-workbench.exe (or custom viewer path in Preferences) and opens your active .fchk or .log results.",
            syntax: "Utilities -> External PDB Viewer",
            tutorial_steps: &[
                "1. Complete a calculation so Active .fchk / .log is populated.",
                "2. Click 'Open in Molecular-Workbench' to inspect full 3D WebGPU/OpenGL orbitals.",
            ],
            example_deck_idx: None,
        },
        HelpTopic::Viz3DMolecule => TopicDoc {
            id: HelpTopic::Viz3DMolecule,
            title: "3D Molecule, Forces & Dipole Graph",
            category: "3D Visualization",
            brief: "Interactive rotatable 3D atomic structure with covalent bonds, Dipole arrow (Debye), and analytical Forces.",
            status_hint: "Drag to orbit, right-drag to pan, scroll to zoom the 3D molecular result.",
            details: "Renders CPK-colored shaded spheres with perspective depth-sorting, analytical gradient arrows (-∇E), and total dipole vector (μ) directly inside OpenQC-RS.",
            syntax: "3D Results Tab -> Structure / Forces",
            tutorial_steps: &[
                "1. Run any SP, Force, or Opt calculation.",
                "2. Switch to '3D Results' tab; left-drag to rotate, scroll to zoom.",
                "3. Toggle Dipole Vector and Gradient Arrows overlays.",
            ],
            example_deck_idx: Some(2),
        },
        HelpTopic::Viz3DOptSurface => TopicDoc {
            id: HelpTopic::Viz3DOptSurface,
            title: "3D Optimization Energy Landscape",
            category: "3D Visualization",
            brief: "Interactive 3D wireframe PES surface & trajectory over principal geometry coordinates (q1, q2, ΔE).",
            status_hint: "Inspect 3D optimization trajectory over reduced internal displacement coordinates.",
            details: "Projects the multi-step optimization coordinates onto their top 2 principal displacement directions (q1, q2) and renders an interpolated 3D potential energy surface (kcal/mol) with the optimization path.",
            syntax: "3D Results Tab -> 3D Opt Surface",
            tutorial_steps: &[
                "1. Run an Opt or Opt=ML calculation (e.g. Sample Deck 1 or 2).",
                "2. Select '3D Opt Surface' inside the 3D Results tab and drag to inspect the energy valley.",
            ],
            example_deck_idx: Some(1),
        },
        HelpTopic::Viz3DIsosurface => TopicDoc {
            id: HelpTopic::Viz3DIsosurface,
            title: "3D Orbital / Density / ESP Isosurface",
            category: "3D Visualization",
            brief: "Interactive 3D phase-colored volumetric point-cloud for HOMO, LUMO, Density, Spin, or ESP.",
            status_hint: "Adjust isovalue threshold and orbit 3D electron density, MO lobes, or ESP.",
            details: "Computes or loads a 3D volumetric grid and plots depth-sorted positive (+ψ blue/cyan) and negative (-ψ orange/red) lobes or Electrostatic Potential color gradients around the 3D molecule.",
            syntax: "3D Results Tab -> 3D Isosurface (from .ochk / .cub)",
            tutorial_steps: &[
                "1. Complete any SCF job (creates .ochk).",
                "2. Open '3D Results' -> '3D Isosurface', choose HOMO/LUMO/Density/ESP, and click 'Render 3D Field'.",
                "3. Drag the Isovalue slider to expand or tighten orbital lobes.",
            ],
            example_deck_idx: Some(2),
        },
        HelpTopic::Viz3DNormalModes => TopicDoc {
            id: HelpTopic::Viz3DNormalModes,
            title: "3D Vibrational Modes & IR Spectrum",
            category: "3D Visualization",
            brief: "Animate 3D normal-mode nuclear vibrations alongside a Lorentzian-broadened IR absorption spectrum.",
            status_hint: "Play/Pause 3D normal-mode oscillations and inspect IR peaks (cm^-1).",
            details: "Displays every harmonic vibrational frequency computed by Freq or FreqChk, animates exact displacement eigenvectors in 3D, and plots broadened IR intensities (km/mol).",
            syntax: "3D Results Tab -> 3D Vibrations & IR",
            tutorial_steps: &[
                "1. Run a Freq or Opt+Freq job (Sample Deck 1).",
                "2. Select '3D Vibrations & IR' in the 3D Results tab and pick Mode #1, #2, or #3 to animate.",
            ],
            example_deck_idx: Some(0),
        },
        HelpTopic::Viz3DSpectraAndPath => TopicDoc {
            id: HelpTopic::Viz3DSpectraAndPath,
            title: "Spectra & Reaction Path Plots (Scan / IRC / NMR / Raman)",
            category: "3D Visualization",
            brief: "Interactive plots for Relaxed/Rigid Scans, IRC reaction coordinates, Raman scattering spectra, NMR shieldings, and CHELPG charges.",
            status_hint: "Visualize PES Scan/IRC barrier profiles, Raman peaks, NMR ppm shifts, and ESP charges.",
            details: "Plots relative energy profiles (kcal/mol) for coordinate Scans and Gonzalez-Schlegel IRC paths, Lorentzian-broadened Raman scattering activities (A^4/amu), plus per-atom NMR isotropic shieldings (ppm) and CHELPG/MK electrostatic partial charges.",
            syntax: "3D Results Tab -> Spectra & Reaction Path",
            tutorial_steps: &[
                "1. Run a Scan, IRC, Freq=Raman, NMR, or Pop=CHELPG calculation.",
                "2. Switch to '3D Results Visualizer' -> 'Spectra & Reaction Path' to inspect curves and tables.",
            ],
            example_deck_idx: None,
        },
        HelpTopic::ConvergencePlot => TopicDoc {
            id: HelpTopic::ConvergencePlot,
            title: "SCF & Optimization Convergence Plot",
            category: "Output & Inspection",
            brief: "2D energy/gradient convergence trace plotted live across SCF cycles and geometry steps.",
            status_hint: "Monitor Hartree energy & gradient norm decrease per cycle.",
            details: "Plots live SCF total energy convergence and Opt MaxForce/Energy progression to diagnose DIIS oscillations or optimization progress.",
            syntax: "Convergence Plot Tab",
            tutorial_steps: &[
                "1. Launch a job and watch the Convergence Plot tab update live per cycle.",
            ],
            example_deck_idx: None,
        },
        HelpTopic::OutputLog => TopicDoc {
            id: HelpTopic::OutputLog,
            title: "Processing Output Stream & .log Viewer",
            category: "Output & Inspection",
            brief: "Live monospace engine output stream plus full Gaussian-compatible .log report upon completion.",
            status_hint: "Inspect live SCF iterations, orbital energies, Mulliken charges, and termination lines.",
            details: "Streams real-time cycle telemetry during calculation (mimicking Gaussian's scrolling blue-slate output stream cleanly in modern dark/light styling) and loads the complete archival .log file upon Normal Termination.",
            syntax: "Processing Output Tab",
            tutorial_steps: &[
                "1. Use the Search bar above Output to jump to 'SCF Done:', 'Mulliken', or 'Harmonic frequencies'.",
            ],
            example_deck_idx: None,
        },
    }
}

/// Persistent UI state for the interactive hover card and Tutorial/Details drawer.
#[derive(Debug, Clone)]
pub struct HelpSystemState {
    pub drawer_open: bool,
    pub selected_topic: HelpTopic,
    pub tutorial_filter: String,
    pub status_bar_hint: String,
    hovered_card: Option<(HelpTopic, egui::Rect, egui::Pos2)>,
    popup_rect: Option<egui::Rect>,
    seen_topic_this_frame: bool,
}

impl Default for HelpSystemState {
    fn default() -> Self {
        Self {
            drawer_open: false,
            selected_topic: HelpTopic::BeginProcessing,
            tutorial_filter: String::new(),
            status_bar_hint: "Ready — Hover any control for a brief tip + tutorial link (F1 for Help).".into(),
            hovered_card: None,
            popup_rect: None,
            seen_topic_this_frame: false,
        }
    }
}

impl HelpSystemState {
    pub fn begin_frame(&mut self) {
        self.seen_topic_this_frame = false;
    }

    pub fn open_topic(&mut self, topic: HelpTopic) {
        self.selected_topic = topic;
        self.drawer_open = true;
        self.hovered_card = None;
    }

    /// Register hover tooltip + status hint + `"More details & tutorial"` trigger on `resp`.
    pub fn bind(&mut self, ui: &egui::Ui, resp: &egui::Response, topic: HelpTopic) {
        let doc = topic_doc(topic);
        if resp.hovered() {
            self.status_bar_hint = doc.status_hint.to_string();
            self.seen_topic_this_frame = true;
            let pointer_pos = ui.input(|i| i.pointer.hover_pos()).unwrap_or(resp.rect.left_bottom());
            self.hovered_card = Some((topic, resp.rect, pointer_pos));
            if ui.input(|i| i.key_pressed(egui::Key::F1)) {
                self.open_topic(topic);
            }
        }
    }

    /// Render the floating interactive tooltip card (brief summary + clickable `"More details & tutorial ->"` link)
    /// and clear it only when pointer leaves both the trigger widget and the tooltip card itself.
    pub fn show_interactive_tooltip(&mut self, ctx: &egui::Context) {
        let Some((topic, trigger_rect, anchor_pos)) = self.hovered_card else {
            return;
        };
        let pointer = ctx.input(|i| i.pointer.hover_pos());
        let over_trigger = pointer.is_some_and(|p| trigger_rect.expand(4.0).contains(p));
        let over_popup = pointer.is_some_and(|p| {
            self.popup_rect.is_some_and(|r| r.expand(10.0).contains(p))
        });

        if !over_trigger && !over_popup && !self.seen_topic_this_frame {
            self.hovered_card = None;
            self.popup_rect = None;
            return;
        }

        let doc = topic_doc(topic);
        let screen = ctx.content_rect();
        let pos_x = (trigger_rect.left().min(anchor_pos.x)).clamp(8.0, (screen.max.x - 360.0).max(8.0));
        let pos_y = if trigger_rect.bottom() + 135.0 < screen.max.y {
            trigger_rect.bottom() + 4.0
        } else {
            (trigger_rect.top() - 135.0).max(8.0)
        };

        let area_resp = egui::Area::new(egui::Id::NULL.with("openqc_interactive_hover_tooltip"))
            .order(egui::Order::Tooltip)
            .fixed_pos(egui::pos2(pos_x, pos_y))
            .show(ctx, |ui| {
                egui::Frame::popup(ui.style())
                    .fill(Color32::from_rgb(28, 33, 44))
                    .stroke(egui::Stroke::new(1.0, Color32::from_rgb(90, 140, 210)))
                    .corner_radius(6.0)
                    .inner_margin(10.0)
                    .show(ui, |ui| {
                        ui.set_max_width(340.0);
                        ui.horizontal(|ui| {
                            ui.label(RichText::new(doc.title).strong().color(Color32::WHITE));
                            ui.label(
                                RichText::new(format!("[{}]", doc.category))
                                    .small()
                                    .color(Color32::from_rgb(150, 190, 240)),
                            );
                        });
                        ui.label(RichText::new(doc.brief).small().color(Color32::LIGHT_GRAY));
                        ui.add_space(4.0);
                        ui.horizontal(|ui| {
                            if ui
                                .link(
                                    RichText::new("More details & tutorial ->")
                                        .small()
                                        .color(Color32::from_rgb(110, 200, 255)),
                                )
                                .clicked()
                            {
                                self.open_topic(topic);
                            }
                            ui.label(
                                RichText::new("(or press F1)")
                                    .small()
                                    .color(Color32::GRAY),
                            );
                        });
                    });
            });
        self.popup_rect = Some(area_resp.response.rect);
    }

    /// Render the full Tutorial & Function Reference window when opened via link, menu, or F1.
    /// Returns `Some(gjf_text)` if the user clicked "Load Tutorial Example into Editor".
    pub fn show_tutorial_window(&mut self, ctx: &egui::Context) -> Option<(&'static str, &'static str)> {
        if !self.drawer_open {
            return None;
        }
        let mut load_example = None;
        let mut open = self.drawer_open;
        egui::Window::new("OpenQC-RS Function Guide & Interactive Tutorials")
            .open(&mut open)
            .default_size([760.0, 520.0])
            .resizable(true)
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    ui.label("Filter topics:");
                    ui.text_edit_singleline(&mut self.tutorial_filter);
                    if ui.button("Clear").clicked() {
                        self.tutorial_filter.clear();
                    }
                });
                ui.separator();
                let filter_low = self.tutorial_filter.trim().to_ascii_lowercase();
                ui.columns(2, |cols| {
                    cols[0].set_max_width(250.0);
                    egui::ScrollArea::vertical()
                        .id_salt("tutorial_topic_list")
                        .show(&mut cols[0], |ui| {
                            for &t in ALL_TOPICS {
                                let d = topic_doc(t);
                                if !filter_low.is_empty()
                                    && !d.title.to_ascii_lowercase().contains(&filter_low)
                                    && !d.category.to_ascii_lowercase().contains(&filter_low)
                                    && !d.brief.to_ascii_lowercase().contains(&filter_low)
                                {
                                    continue;
                                }
                                let selected = self.selected_topic == t;
                                if ui
                                    .selectable_label(selected, format!("{} ({})", d.title, d.category))
                                    .clicked()
                                {
                                    self.selected_topic = t;
                                }
                            }
                        });

                    let doc = topic_doc(self.selected_topic);
                    egui::ScrollArea::vertical()
                        .id_salt("tutorial_topic_detail")
                        .show(&mut cols[1], |ui| {
                            ui.heading(doc.title);
                            ui.label(
                                RichText::new(format!("Category: {}", doc.category))
                                    .color(Color32::from_rgb(130, 190, 255)),
                            );
                            ui.add_space(6.0);
                            ui.label(doc.details);
                            ui.add_space(8.0);
                            ui.strong("Syntax / Command Reference:");
                            ui.code(doc.syntax);
                            ui.add_space(8.0);
                            ui.strong("Step-by-Step Tutorial:");
                            for step in doc.tutorial_steps {
                                ui.label(*step);
                            }
                            if let Some(ex_idx) = doc.example_deck_idx
                                && let Some(sample) = SAMPLE_DECKS.get(ex_idx)
                            {
                                ui.add_space(10.0);
                                if ui
                                    .button(format!("Load Tutorial Example: {}", sample.label))
                                    .clicked()
                                {
                                    load_example = Some((sample.stem, sample.gjf));
                                }
                            }
                        });
                });
            });
        self.drawer_open = open;
        load_example
    }
}
