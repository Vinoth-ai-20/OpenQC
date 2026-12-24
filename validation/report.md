# OpenQC Validation Report

| ID | Feature | Molecule | Basis (`conv`) | Property | Reference | OpenQC | `\|diff\|` | Tol | Status |
|---|---|---|---|---|---|---|---|---|---|
| `h2o_rhf_631gd` | RHF | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.0105059978` | `-76.0105059978` | `1.563e-12` | `1.0e-6` | **PASS** |
| `benzene_rhf_sto3g` | RHF | benzene | STO-3G (`cartesian`) | `energy_ha` | `-227.8906924435` | `-227.8906924435` | `7.248e-12` | `1.0e-6` | **PASS** |
| `benzene_rhf_631gd` | RHF | benzene | 6-31G(d) (`cartesian`) | `energy_ha` | `-230.7020644674` | `-230.7020644674` | `9.635e-12` | `1.0e-6` | **PASS** |
| `ch3_uhf_631gd` | UHF | ch3 | 6-31G(d) (`cartesian`) | `energy_ha` | `-39.5589020852` | `-39.5589020852` | `7.816e-13` | `1.0e-6` | **PASS** |
| `ch3_rohf_631gd` | ROHF | ch3 | 6-31G(d) (`cartesian`) | `energy_ha` | `-39.5545868687` | `-39.5545868687` | `9.379e-13` | `1.0e-6` | **PASS** |
| `oh_minus_rhf_631gd` | RHF | oh_minus | 6-31G(d) (`cartesian`) | `energy_ha` | `-75.3265965473` | `-75.3265965473` | `1.705e-13` | `1.0e-6` | **PASS** |
| `h2o_rhf_631plusgd` | RHF | h2o | 6-31+G(d) (`cartesian`) | `energy_ha` | `-76.0174425007` | `-76.0174425007` | `1.364e-12` | `1.0e-6` | **PASS** |
| `co_rhf_def2svp` | RHF | co | def2-SVP (`spherical`) | `energy_ha` | `-112.6457124754` | `-112.6457124754` | `4.334e-12` | `1.0e-6` | **PASS** |
| `h2o_b3lyp_631gd_coarse_grid` | B3LYP (coarse same-grid control) | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.4087025830` | `-76.4087025830` | `9.237e-13` | `1.0e-8` | **PASS** |
| `h2o_b3lyp_631gd_same_grid` | B3LYP | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.4087298777` | `-76.4087298777` | `8.242e-13` | `1.0e-7` | **PASS** |
| `h2o_pbe_631gd_same_grid` | PBE | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3218438331` | `-76.3218438331` | `1.904e-12` | `1.0e-7` | **PASS** |
| `h2o_blyp_631gd_same_grid` | BLYP | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3876873357` | `-76.3876873357` | `2.245e-12` | `1.0e-7` | **PASS** |
| `h2o_pbe0_631gd_same_grid` | PBE0 | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3255803891` | `-76.3255803891` | `9.948e-14` | `1.0e-7` | **PASS** |
| `h2o_svwn5_631gd_same_grid` | SVWN5 | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-75.8443833052` | `-75.8443833052` | `1.776e-12` | `1.0e-7` | **PASS** |
| `h2o_tpss_631gd_same_grid` | TPSS | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.4102400442` | `-76.4102400442` | `4.040e-11` | `1.0e-7` | **PASS** |
| `h2o_m062x_631gd_same_grid` | M06-2X | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3732859340` | `-76.3732859340` | `7.532e-13` | `1.0e-7` | **PASS** |
| `h2o_wb97xd_631gd_same_grid` | wB97X-D | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3869912683` | `-76.3869912683` | `1.421e-14` | `1.0e-7` | **PASS** |
| `h2o_b3lyp_631gd_conv_grid` | B3LYP | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.4087298777` | `-76.4087298777` | `7.674e-13` | `1.0e-5` | **PASS** |
| `h2o_pbe_631gd_conv_grid` | PBE | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3218438331` | `-76.3218438331` | `1.876e-12` | `1.0e-5` | **PASS** |
| `h2o_blyp_631gd_conv_grid` | BLYP | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3876873357` | `-76.3876873357` | `2.174e-12` | `1.0e-5` | **PASS** |
| `h2o_pbe0_631gd_conv_grid` | PBE0 | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3255803891` | `-76.3255803891` | `1.563e-13` | `1.0e-5` | **PASS** |
| `h2o_svwn5_631gd_conv_grid` | SVWN5 | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-75.8443833052` | `-75.8443833052` | `1.720e-12` | `1.0e-5` | **PASS** |
| `h2o_tpss_631gd_conv_grid` | TPSS | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.4102400442` | `-76.4102400442` | `4.044e-11` | `1.0e-5` | **PASS** |
| `h2o_m062x_631gd_conv_grid` | M06-2X | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3732859340` | `-76.3732859340` | `5.969e-13` | `1.0e-5` | **PASS** |
| `h2o_wb97xd_631gd_conv_grid` | wB97X-D | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3869912683` | `-76.3869912683` | `2.842e-14` | `1.0e-5` | **PASS** |
| `ch3_ub3lyp_631gd_conv_grid` | UB3LYP | ch3 | 6-31G(d) (`cartesian`) | `energy_ha` | `-39.8382632207` | `-39.8382632207` | `7.248e-13` | `1.0e-5` | **PASS** |
| `h2o_rhf_631gd_grad` | Force | h2o | 6-31G(d) (`cartesian`) | `gradient_max_ha_bohr` | `0.0155116` | `0.0155116` | `1.168e-9` | `1.0e-5` | **PASS** |
| `h2o_b3lyp_631gd_grad` | Force | h2o | 6-31G(d) (`cartesian`) | `gradient_max_ha_bohr` | `0.0139594` | `0.0139594` | `3.418e-10` | `1.0e-5` | **PASS** |
| `h2o_rhf_631gd_dipole` | Dipole | h2o | 6-31G(d) (`cartesian`) | `dipole_au` | `0.875757` | `0.875757` | `3.316e-8` | `1.0e-4` | **PASS** |
| `h2o_b3lyp_631gd_dipole` | Dipole | h2o | 6-31G(d) (`cartesian`) | `dipole_au` | `0.817935` | `0.817935` | `7.190e-8` | `1.0e-4` | **PASS** |
| `h2o_rhf_sto3g_freq` | Freq | h2o_opt_pyscf | STO-3G (`cartesian`) | `freq_cm1` | `[2169.42, 4138.93, 4390.37]` | `[2169.37, 4138.94, 4390.38]` | `5.297e-2` | `1.0e0` | **PASS** |
| `h2o_mp2_631gd` | MP2 | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.1990257173` | `-76.1990257172` | `8.855e-11` | `1.0e-6` | **PASS** |
| `ch3_ump2_sto3g` | UMP2 | ch3 | STO-3G (`cartesian`) | `energy_ha` | `-39.1149970698` | `-39.1149970698` | `2.565e-12` | `1.0e-6` | **PASS** |
| `h2o_ccsd_sto3g` | CCSD | h2o | STO-3G (`cartesian`) | `energy_ha` | `-75.0124545157` | `-75.0124545161` | `3.861e-10` | `1.0e-6` | **PASS** |
| `hi_rhf_lanl2dz` | ECP/GenECP | hi | LANL2DZ (`cartesian`) | `energy_ha` | `-11.7260801421` | `-11.7260801421` | `3.908e-14` | `1.0e-5` | **PASS** |
| `ecp_diag_hi_lanl2dz` | ECP/GenECP (HI 1e/ECP diag) | hi | LANL2DZ (`cartesian`) | `ecp_diag` | `nelec=8` | `nelec=8, dS=4.24e-11, dH0=3.22e-11, dH1=3.15e-11` | `4.238e-11` | `1.0e-8` | **PASS** |
| `ecp_diag_i_lanl2dz` | ECP/GenECP (I atom 1e/ECP diag) | i_atom | LANL2DZ (`cartesian`) | `ecp_diag` | `nelec=7` | `nelec=7, dS=4.22e-15, dH0=5.24e-14, dH1=2.00e-13` | `1.998e-13` | `1.0e-8` | **PASS** |
| `ecp_params_i_lanl2dz` | ECP/GenECP (I atom ECP params) | i_atom | LANL2DZ (`cartesian`) | `ecp_params` | `20 terms` | `max_d=0.00e0` | `0.000e0` | `1.0e-10` | **PASS** |
| `ecp_diag_i_lanl2dz_local` | ECP/GenECP (I atom ablation: local) | i_atom | LANL2DZ (`cartesian`) | `ecp_diag` | `nelec=7` | `nelec=7, dS=4.22e-15, dH0=5.24e-14, dH1=1.51e-13` | `1.510e-13` | `1.0e-8` | **PASS** |
| `ecp_diag_i_lanl2dz_local_s` | ECP/GenECP (I atom ablation: local+s) | i_atom | LANL2DZ (`cartesian`) | `ecp_diag` | `nelec=7` | `nelec=7, dS=4.22e-15, dH0=5.24e-14, dH1=2.00e-13` | `1.998e-13` | `1.0e-8` | **PASS** |
| `ecp_diag_i_lanl2dz_local_sp` | ECP/GenECP (I atom ablation: local+s+p) | i_atom | LANL2DZ (`cartesian`) | `ecp_diag` | `nelec=7` | `nelec=7, dS=4.22e-15, dH0=5.24e-14, dH1=2.00e-13` | `1.998e-13` | `1.0e-8` | **PASS** |
| `h2o_rhf_631pgdp` | RHF | h2o | 6-31+G(d,p) (`cartesian`) | `energy_ha` | `-76.0306504156` | `-76.0306504156` | `1.890e-12` | `1.0e-6` | **PASS** |
| `h2o_b3lyp_631pgdp_same_grid` | B3LYP | h2o | 6-31+G(d,p) (`cartesian`) | `energy_ha` | `-76.4338893206` | `-76.4338893206` | `9.521e-13` | `1.0e-6` | **PASS** |
| `h2o_rhf_631ppgdp` | RHF | h2o | 6-31++G(d,p) (`cartesian`) | `energy_ha` | `-76.0307411261` | `-76.0307411261` | `1.748e-12` | `1.0e-6` | **PASS** |
| `h2o_rhf_6311pgdp` | RHF | h2o | 6-311+G(d,p) (`spherical`) | `energy_ha` | `-76.0526885120` | `-76.0526885120` | `1.606e-12` | `1.0e-6` | **PASS** |
| `h2o_rhf_6311ppgdp` | RHF | h2o | 6-311++G(d,p) (`spherical`) | `energy_ha` | `-76.0528072896` | `-76.0528072896` | `1.990e-12` | `1.0e-6` | **PASS** |
| `h2o_b3lyp_6311ppgdp_same_grid` | B3LYP | h2o | 6-311++G(d,p) (`spherical`) | `energy_ha` | `-76.4584834637` | `-76.4584834637` | `7.105e-13` | `1.0e-6` | **PASS** |
| `h2o_rhf_6311g_2df_2pd` | RHF | h2o | 6-311G(2df,2pd) (`spherical`) | `energy_ha` | `-76.0518807283` | `-76.0518807283` | `3.425e-12` | `1.0e-6` | **PASS** |
| `h2o_b3lyp_6311g_2df_2pd_same_grid` | B3LYP | h2o | 6-311G(2df,2pd) (`spherical`) | `energy_ha` | `-76.4533976788` | `-76.4533976788` | `2.842e-13` | `1.0e-6` | **PASS** |
| `h2o_rhf_def2svpd` | RHF | h2o | def2-SVPD (`spherical`) | `energy_ha` | `-75.9742231049` | `-75.9742231049` | `2.132e-12` | `1.0e-6` | **PASS** |
| `h2o_b3lyp_def2svpd_same_grid` | B3LYP | h2o | def2-SVPD (`spherical`) | `energy_ha` | `-76.3802932364` | `-76.3802932364` | `1.194e-12` | `1.0e-6` | **PASS** |
| `h2o_rhf_def2tzvp` | RHF | h2o | def2-TZVP (`spherical`) | `energy_ha` | `-76.0590063146` | `-76.0590063146` | `2.075e-12` | `1.0e-6` | **PASS** |
| `h2o_b3lyp_def2tzvp_same_grid` | B3LYP | h2o | def2-TZVP (`spherical`) | `energy_ha` | `-76.4629273049` | `-76.4629273049` | `8.953e-13` | `1.0e-6` | **PASS** |
| `h2o_rhf_def2tzvp_grad` | RHF | h2o | def2-TZVP (`spherical`) | `gradient_max_ha_bohr` | `0.0239019` | `0.0239018` | `6.523e-9` | `1.0e-5` | **PASS** |
| `h2s_rhf_def2tzvp` | RHF | h2s | def2-TZVP (`spherical`) | `energy_ha` | `-398.7065977196` | `-398.7065977196` | `1.023e-12` | `1.0e-6` | **PASS** |
| `h2s_b3lyp_def2tzvp_same_grid` | B3LYP | h2s | def2-TZVP (`spherical`) | `energy_ha` | `-399.4252952356` | `-399.4252952356` | `1.535e-12` | `1.0e-6` | **PASS** |
| `ch3_uhf_def2tzvp` | UHF | ch3 | def2-TZVP (`spherical`) | `energy_ha` | `-39.5776955503` | `-39.5776955503` | `1.286e-12` | `1.0e-6` | **PASS** |
| `h2o_rhf_def2tzvpp` | RHF | h2o | def2-TZVPP (`spherical`) | `energy_ha` | `-76.0624795373` | `-76.0624795373` | `1.933e-12` | `1.0e-6` | **PASS** |
| `h2o_rhf_def2tzvpd` | RHF | h2o | def2-TZVPD (`spherical`) | `energy_ha` | `-76.0612416747` | `-76.0612416747` | `1.705e-12` | `1.0e-6` | **PASS** |
| `h2o_rhf_ccpvtz` | RHF | h2o | cc-pVTZ (`spherical`) | `energy_ha` | `-76.0571290333` | `-76.0571290333` | `3.794e-12` | `1.0e-6` | **PASS** |
| `h2o_b3lyp_ccpvtz_same_grid` | B3LYP | h2o | cc-pVTZ (`spherical`) | `energy_ha` | `-76.4598160066` | `-76.4598160066` | `7.020e-12` | `1.0e-6` | **PASS** |
| `h2o_rhf_ccpvtz_grad` | RHF | h2o | cc-pVTZ (`spherical`) | `gradient_max_ha_bohr` | `0.0247799` | `0.0247799` | `1.189e-10` | `1.0e-5` | **PASS** |
| `h2s_rhf_ccpvtz` | RHF | h2s | cc-pVTZ (`spherical`) | `energy_ha` | `-398.7129538450` | `-398.7129538450` | `1.933e-12` | `1.0e-6` | **PASS** |
| `ch3_uhf_ccpvtz` | UHF | ch3 | cc-pVTZ (`spherical`) | `energy_ha` | `-39.5774744192` | `-39.5774744192` | `1.123e-12` | `1.0e-6` | **PASS** |
| `co2_rhf_ccpvtz` | RHF | co2 | cc-pVTZ (`spherical`) | `energy_ha` | `-187.7072564637` | `-187.7072564637` | `6.736e-12` | `1.0e-6` | **PASS** |
| `h2o_rhf_augccpvtz` | RHF | h2o | aug-cc-pVTZ (`spherical`) | `energy_ha` | `-76.0605744971` | `-76.0605744971` | `2.828e-12` | `1.0e-6` | **PASS** |
| `o2_anion_uhf_augccpvtz` | UHF | o2_anion | aug-cc-pVTZ (`spherical`) | `energy_ha` | `-149.6456533083` | `-149.6456533083` | `3.809e-12` | `1.0e-6` | **PASS** |
| `o2_anion_ub3lyp_augccpvtz_same_grid` | B3LYP | o2_anion | aug-cc-pVTZ (`spherical`) | `energy_ha` | `-150.4042593307` | `-150.4042593303` | `3.500e-10` | `1.0e-6` | **PASS** |
