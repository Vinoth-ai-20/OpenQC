# OpenQC Validation Report

| ID | Feature | Molecule | Basis (`conv`) | Property | Reference | OpenQC | `|diff|` | Tol | Status |
|---|---|---|---|---|---|---|---|---|---|
| `h2o_rhf_631gd` | RHF | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.0105059978` | `-76.0105059978` | `1.464e-12` | `1.0e-6` | **PASS** |
| `benzene_rhf_sto3g` | RHF | benzene | STO-3G (`cartesian`) | `energy_ha` | `-227.8906924435` | `-227.8906924435` | `6.906e-12` | `1.0e-6` | **PASS** |
| `benzene_rhf_631gd` | RHF | benzene | 6-31G(d) (`cartesian`) | `energy_ha` | `-230.7020644674` | `-230.7020644674` | `9.294e-12` | `1.0e-6` | **PASS** |
| `ch3_uhf_631gd` | UHF | ch3 | 6-31G(d) (`cartesian`) | `energy_ha` | `-39.5589020852` | `-39.5589020852` | `8.384e-13` | `1.0e-6` | **PASS** |
| `ch3_rohf_631gd` | ROHF | ch3 | 6-31G(d) (`cartesian`) | `energy_ha` | `-39.5545868687` | `-39.5545868687` | `9.877e-13` | `1.0e-6` | **PASS** |
| `oh_minus_rhf_631gd` | RHF | oh_minus | 6-31G(d) (`cartesian`) | `energy_ha` | `-75.3265965473` | `-75.3265965473` | `2.132e-13` | `1.0e-6` | **PASS** |
| `h2o_rhf_631plusgd` | RHF | h2o | 6-31+G(d) (`cartesian`) | `energy_ha` | `-76.0174425007` | `-76.0174425007` | `1.336e-12` | `1.0e-6` | **PASS** |
| `co_rhf_def2svp` | RHF | co | def2-SVP (`spherical`) | `energy_ha` | `-112.6457124754` | `-112.6457124754` | `4.221e-12` | `1.0e-6` | **PASS** |
| `h2o_b3lyp_631gd_coarse_grid` | B3LYP (coarse same-grid control) | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `pending` | `not run` | `-` | `1.0e-8` | **PENDING_REF** |
| `h2o_b3lyp_631gd_same_grid` | B3LYP | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.4087298777` | `-76.4087298777` | `1.009e-12` | `1.0e-7` | **PASS** |
| `h2o_pbe_631gd_same_grid` | PBE | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3218438331` | `-76.3218438331` | `1.890e-12` | `1.0e-7` | **PASS** |
| `h2o_blyp_631gd_same_grid` | BLYP | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3876873357` | `-76.3876873357` | `2.203e-12` | `1.0e-7` | **PASS** |
| `h2o_pbe0_631gd_same_grid` | PBE0 | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3255803891` | `-76.3255803891` | `7.958e-13` | `1.0e-7` | **PASS** |
| `h2o_svwn5_631gd_same_grid` | SVWN5 | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-75.8443833052` | `-75.8443833052` | `1.734e-12` | `1.0e-7` | **PASS** |
| `h2o_tpss_631gd_same_grid` | TPSS | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.4102400442` | `-76.4102438372` | `3.793e-6` | `1.0e-7` | **KNOWN_MISMATCH** |
| `h2o_m062x_631gd_same_grid` | M06-2X | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3732859340` | `-76.3732859340` | `6.395e-13` | `1.0e-7` | **PASS** |
| `h2o_wb97xd_631gd_same_grid` | wB97X-D | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3869912683` | `-76.3869258178` | `6.545e-5` | `1.0e-7` | **KNOWN_MISMATCH** |
| `h2o_b3lyp_631gd_conv_grid` | B3LYP | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.4087298777` | `-76.4087298777` | `1.108e-12` | `1.0e-5` | **PASS** |
| `h2o_pbe_631gd_conv_grid` | PBE | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3218438331` | `-76.3218438331` | `1.961e-12` | `1.0e-5` | **PASS** |
| `h2o_blyp_631gd_conv_grid` | BLYP | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3876873357` | `-76.3876873357` | `2.188e-12` | `1.0e-5` | **PASS** |
| `h2o_pbe0_631gd_conv_grid` | PBE0 | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3255803891` | `-76.3255803891` | `4.974e-13` | `1.0e-5` | **PASS** |
| `h2o_svwn5_631gd_conv_grid` | SVWN5 | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-75.8443833052` | `-75.8443833052` | `1.606e-12` | `1.0e-5` | **PASS** |
| `h2o_tpss_631gd_conv_grid` | TPSS | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.4102400442` | `-76.4102438372` | `3.793e-6` | `1.0e-5` | **PASS** |
| `h2o_m062x_631gd_conv_grid` | M06-2X | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3732859340` | `-76.3732859340` | `7.390e-13` | `1.0e-5` | **PASS** |
| `h2o_wb97xd_631gd_conv_grid` | wB97X-D | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3869912683` | `-76.3869258178` | `6.545e-5` | `1.0e-5` | **KNOWN_MISMATCH** |
| `ch3_ub3lyp_631gd_conv_grid` | UB3LYP | ch3 | 6-31G(d) (`cartesian`) | `energy_ha` | `-39.8382632207` | `-39.8382632207` | `7.319e-13` | `1.0e-5` | **PASS** |
| `h2o_rhf_631gd_grad` | Force | h2o | 6-31G(d) (`cartesian`) | `gradient_max_ha_bohr` | `0.0155116` | `0.0155116` | `1.168e-9` | `1.0e-5` | **PASS** |
| `h2o_b3lyp_631gd_grad` | Force | h2o | 6-31G(d) (`cartesian`) | `gradient_max_ha_bohr` | `0.0139594` | `0.0139594` | `3.388e-10` | `1.0e-5` | **PASS** |
| `h2o_rhf_631gd_dipole` | Dipole | h2o | 6-31G(d) (`cartesian`) | `dipole_au` | `0.875757` | `0.875757` | `2.465e-8` | `1.0e-4` | **PASS** |
| `h2o_b3lyp_631gd_dipole` | Dipole | h2o | 6-31G(d) (`cartesian`) | `dipole_au` | `0.817935` | `0.817935` | `1.858e-8` | `1.0e-4` | **PASS** |
| `h2o_rhf_sto3g_freq` | Freq | h2o_opt_pyscf | STO-3G (`cartesian`) | `freq_cm1` | `[2169.42, 4138.93, 4390.37]` | `[2169.38, 4138.95, 4390.38]` | `4.804e-2` | `1.0e0` | **PASS** |
| `h2o_mp2_631gd` | MP2 | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.1990257173` | `-76.1990257172` | `8.839e-11` | `1.0e-6` | **PASS** |
| `ch3_ump2_sto3g` | UMP2 | ch3 | STO-3G (`cartesian`) | `energy_ha` | `-39.1149970698` | `-39.1149970698` | `2.551e-12` | `1.0e-6` | **PASS** |
| `h2o_ccsd_sto3g` | CCSD | h2o | STO-3G (`cartesian`) | `energy_ha` | `-75.0124545157` | `-75.0124545161` | `3.860e-10` | `1.0e-6` | **PASS** |
| `hi_rhf_lanl2dz` | ECP/GenECP | hi | LANL2DZ (`cartesian`) | `energy_ha` | `-11.5283909357` | `-11.7260801421` | `1.977e-1` | `1.0e-5` | **KNOWN_MISMATCH** |
