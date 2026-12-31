# OpenQC Validation Report

| ID | Feature | Molecule | Basis (`conv`) | Property | Reference | OpenQC | `\|diff\|` | Tol | Status |
|---|---|---|---|---|---|---|---|---|---|
| `h2o_rhf_631gd` | RHF | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.0105059978` | `-76.0105059978` | `1.592e-12` | `1.0e-6` | **PASS** |
| `benzene_rhf_sto3g` | RHF | benzene | STO-3G (`cartesian`) | `energy_ha` | `-227.8906924435` | `-227.8906924435` | `6.906e-12` | `1.0e-6` | **PASS** |
| `ch3_uhf_631gd` | UHF | ch3 | 6-31G(d) (`cartesian`) | `energy_ha` | `-39.5589020852` | `-39.5589020852` | `1.180e-12` | `1.0e-6` | **PASS** |
| `ch3_rohf_631gd` | ROHF | ch3 | 6-31G(d) (`cartesian`) | `energy_ha` | `-39.5545868687` | `-39.5545868687` | `1.400e-12` | `1.0e-6` | **PASS** |
| `oh_minus_rhf_631gd` | RHF | oh_minus | 6-31G(d) (`cartesian`) | `energy_ha` | `-75.3265965473` | `-75.3265965473` | `1.421e-13` | `1.0e-6` | **PASS** |
| `h2o_rhf_631plusgd` | RHF | h2o | 6-31+G(d) (`cartesian`) | `energy_ha` | `-76.0174425007` | `-76.0174425007` | `1.393e-12` | `1.0e-6` | **PASS** |
| `co_rhf_def2svp` | RHF | co | def2-SVP (`spherical`) | `energy_ha` | `-112.6457124754` | `-112.6457124754` | `4.491e-12` | `1.0e-6` | **PASS** |
| `h2o_b3lyp_631gd_coarse_grid` | B3LYP (coarse same-grid control) | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.4087025830` | `-76.4087025830` | `7.105e-13` | `1.0e-8` | **PASS** |
| `h2o_b3lyp_631gd_same_grid` | B3LYP | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.4087298777` | `-76.4087298777` | `9.948e-13` | `1.0e-7` | **PASS** |
| `h2o_pbe_631gd_same_grid` | PBE | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3218438331` | `-76.3218438331` | `1.876e-12` | `1.0e-7` | **PASS** |
| `h2o_blyp_631gd_same_grid` | BLYP | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3876873357` | `-76.3876873357` | `2.245e-12` | `1.0e-7` | **PASS** |
| `h2o_pbe0_631gd_same_grid` | PBE0 | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3255803891` | `-76.3255803891` | `2.132e-13` | `1.0e-7` | **PASS** |
| `h2o_svwn5_631gd_same_grid` | SVWN5 | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-75.8443833052` | `-75.8443833052` | `1.876e-12` | `1.0e-7` | **PASS** |
| `h2o_tpss_631gd_same_grid` | TPSS | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.4102400442` | `-76.4102400442` | `4.046e-11` | `1.0e-7` | **PASS** |
| `h2o_m062x_631gd_same_grid` | M06-2X | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3732859340` | `-76.3732859340` | `8.811e-13` | `1.0e-7` | **PASS** |
| `h2o_wb97xd_631gd_same_grid` | wB97X-D | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3869912683` | `-76.3869912683` | `1.421e-14` | `1.0e-7` | **PASS** |
| `h2o_b3lyp_631gd_conv_grid` | B3LYP | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.4087298777` | `-76.4087298777` | `8.384e-13` | `1.0e-5` | **PASS** |
| `h2o_pbe_631gd_conv_grid` | PBE | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3218438331` | `-76.3218438331` | `1.918e-12` | `1.0e-5` | **PASS** |
| `h2o_blyp_631gd_conv_grid` | BLYP | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3876873357` | `-76.3876873357` | `2.160e-12` | `1.0e-5` | **PASS** |
| `h2o_pbe0_631gd_conv_grid` | PBE0 | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3255803891` | `-76.3255803891` | `1.990e-13` | `1.0e-5` | **PASS** |
| `h2o_svwn5_631gd_conv_grid` | SVWN5 | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-75.8443833052` | `-75.8443833052` | `1.734e-12` | `1.0e-5` | **PASS** |
| `h2o_tpss_631gd_conv_grid` | TPSS | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.4102400442` | `-76.4102400442` | `4.043e-11` | `1.0e-5` | **PASS** |
| `h2o_m062x_631gd_conv_grid` | M06-2X | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3732859340` | `-76.3732859340` | `5.826e-13` | `1.0e-5` | **PASS** |
| `h2o_wb97xd_631gd_conv_grid` | wB97X-D | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3869912683` | `-76.3869912683` | `1.421e-14` | `1.0e-5` | **PASS** |
| `ch3_ub3lyp_631gd_conv_grid` | UB3LYP | ch3 | 6-31G(d) (`cartesian`) | `energy_ha` | `-39.8382632207` | `-39.8382632207` | `3.482e-13` | `1.0e-5` | **PASS** |
| `h2o_rhf_631gd_grad` | Force | h2o | 6-31G(d) (`cartesian`) | `gradient_max_ha_bohr` | `0.0155116` | `0.0155116` | `1.168e-9` | `1.0e-5` | **PASS** |
| `h2o_b3lyp_631gd_grad` | Force | h2o | 6-31G(d) (`cartesian`) | `gradient_max_ha_bohr` | `0.0139594` | `0.0139594` | `3.394e-10` | `1.0e-5` | **PASS** |
| `h2o_rhf_631gd_dipole` | Dipole | h2o | 6-31G(d) (`cartesian`) | `dipole_au` | `0.875757` | `0.875757` | `3.316e-8` | `1.0e-4` | **PASS** |
| `h2o_b3lyp_631gd_dipole` | Dipole | h2o | 6-31G(d) (`cartesian`) | `dipole_au` | `0.817935` | `0.817935` | `7.191e-8` | `1.0e-4` | **PASS** |
| `h2o_rhf_sto3g_freq` | Freq | h2o_opt_pyscf | STO-3G (`cartesian`) | `freq_cm1` | `[2169.42, 4138.93, 4390.37]` | `[2169.37, 4138.94, 4390.38]` | `5.297e-2` | `1.0e0` | **PASS** |
| `h2o_mp2_631gd` | MP2 | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.1990257173` | `-76.1990257172` | `8.849e-11` | `1.0e-6` | **PASS** |
| `ch3_ump2_sto3g` | UMP2 | ch3 | STO-3G (`cartesian`) | `energy_ha` | `-39.1149970698` | `-39.1149970698` | `2.522e-12` | `1.0e-6` | **PASS** |
| `h2o_ccsd_sto3g` | CCSD | h2o | STO-3G (`cartesian`) | `energy_ha` | `-75.0124545157` | `-75.0124545161` | `3.861e-10` | `1.0e-6` | **PASS** |
| `hi_rhf_lanl2dz` | ECP/GenECP | hi | LANL2DZ (`cartesian`) | `energy_ha` | `-11.7260801421` | `-11.7260801421` | `3.375e-14` | `1.0e-5` | **PASS** |
| `ecp_diag_hi_lanl2dz` | ECP/GenECP (HI 1e/ECP diag) | hi | LANL2DZ (`cartesian`) | `ecp_diag` | `nelec=8` | `nelec=8, dS=4.24e-11, dH0=3.22e-11, dH1=3.15e-11` | `4.238e-11` | `1.0e-8` | **PASS** |
| `ecp_diag_i_lanl2dz` | ECP/GenECP (I atom 1e/ECP diag) | i_atom | LANL2DZ (`cartesian`) | `ecp_diag` | `nelec=7` | `nelec=7, dS=4.22e-15, dH0=5.24e-14, dH1=2.02e-13` | `2.016e-13` | `1.0e-8` | **PASS** |
| `ecp_params_i_lanl2dz` | ECP/GenECP (I atom ECP params) | i_atom | LANL2DZ (`cartesian`) | `ecp_params` | `20 terms` | `max_d=0.00e0` | `0.000e0` | `1.0e-10` | **PASS** |
| `ecp_diag_i_lanl2dz_local` | ECP/GenECP (I atom ablation: local) | i_atom | LANL2DZ (`cartesian`) | `ecp_diag` | `nelec=7` | `nelec=7, dS=4.22e-15, dH0=5.24e-14, dH1=1.46e-13` | `1.457e-13` | `1.0e-8` | **PASS** |
| `ecp_diag_i_lanl2dz_local_s` | ECP/GenECP (I atom ablation: local+s) | i_atom | LANL2DZ (`cartesian`) | `ecp_diag` | `nelec=7` | `nelec=7, dS=4.22e-15, dH0=5.24e-14, dH1=2.02e-13` | `2.016e-13` | `1.0e-8` | **PASS** |
| `ecp_diag_i_lanl2dz_local_sp` | ECP/GenECP (I atom ablation: local+s+p) | i_atom | LANL2DZ (`cartesian`) | `ecp_diag` | `nelec=7` | `nelec=7, dS=4.22e-15, dH0=5.24e-14, dH1=2.02e-13` | `2.016e-13` | `1.0e-8` | **PASS** |
| `h2o_rhf_631pgdp` | RHF | h2o | 6-31+G(d,p) (`cartesian`) | `energy_ha` | `-76.0306504156` | `-76.0306504156` | `1.961e-12` | `1.0e-6` | **PASS** |
| `h2o_b3lyp_631pgdp_same_grid` | B3LYP | h2o | 6-31+G(d,p) (`cartesian`) | `energy_ha` | `-76.4338893206` | `-76.4338893206` | `8.242e-13` | `1.0e-6` | **PASS** |
| `h2o_rhf_631ppgdp` | RHF | h2o | 6-31++G(d,p) (`cartesian`) | `energy_ha` | `-76.0307411261` | `-76.0307411261` | `1.307e-12` | `1.0e-6` | **PASS** |
| `h2o_rhf_6311pgdp` | RHF | h2o | 6-311+G(d,p) (`spherical`) | `energy_ha` | `-76.0526885120` | `-76.0526885120` | `1.734e-12` | `1.0e-6` | **PASS** |
| `h2o_rhf_6311ppgdp` | RHF | h2o | 6-311++G(d,p) (`spherical`) | `energy_ha` | `-76.0528072896` | `-76.0528072896` | `1.904e-12` | `1.0e-6` | **PASS** |
| `h2o_b3lyp_6311ppgdp_same_grid` | B3LYP | h2o | 6-311++G(d,p) (`spherical`) | `energy_ha` | `-76.4584834637` | `-76.4584834637` | `5.116e-13` | `1.0e-6` | **PASS** |
| `h2o_rhf_6311g_2df_2pd` | RHF | h2o | 6-311G(2df,2pd) (`spherical`) | `energy_ha` | `-76.0518807283` | `-76.0518807283` | `2.828e-12` | `1.0e-6` | **PASS** |
| `h2o_rhf_def2svpd` | RHF | h2o | def2-SVPD (`spherical`) | `energy_ha` | `-75.9742231049` | `-75.9742231049` | `2.075e-12` | `1.0e-6` | **PASS** |
| `h2o_b3lyp_def2svpd_same_grid` | B3LYP | h2o | def2-SVPD (`spherical`) | `energy_ha` | `-76.3802932364` | `-76.3802932364` | `1.151e-12` | `1.0e-6` | **PASS** |
| `h2o_rhf_def2tzvp` | RHF | h2o | def2-TZVP (`spherical`) | `energy_ha` | `-76.0590063146` | `-76.0590063146` | `2.117e-12` | `1.0e-6` | **PASS** |
| `h2o_rhf_ccpvtz` | RHF | h2o | cc-pVTZ (`spherical`) | `energy_ha` | `-76.0571290333` | `-76.0571290333` | `2.970e-12` | `1.0e-6` | **PASS** |
| `h2o_b3lyp_d3bj_disp` | D3BJ | h2o | 6-31G(d) (`cartesian`) | `dispersion_ha` | `-0.0005738755` | `-0.0005738755` | `0.000e0` | `1.0e-9` | **PASS** |
| `benzene_b3lyp_d3bj_disp` | D3BJ | benzene | 6-31G(d) (`cartesian`) | `dispersion_ha` | `-0.0189073799` | `-0.0189073799` | `0.000e0` | `1.0e-9` | **PASS** |
| `glycine_b3lyp_d3bj_disp` | D3BJ | glycine | 6-31G(d) (`cartesian`) | `dispersion_ha` | `-0.0102898377` | `-0.0102898377` | `1.735e-18` | `1.0e-9` | **PASS** |
| `h2s_b3lyp_d3bj_disp` | D3BJ | h2s | 6-31G(d) (`cartesian`) | `dispersion_ha` | `-0.0014015322` | `-0.0014015322` | `0.000e0` | `1.0e-9` | **PASS** |
| `co2_b3lyp_d3bj_disp` | D3BJ | co2 | 6-31G(d) (`cartesian`) | `dispersion_ha` | `-0.0016435188` | `-0.0016435188` | `0.000e0` | `1.0e-9` | **PASS** |
| `h2o_pbe_d3bj_disp` | D3BJ | h2o | 6-31G(d) (`cartesian`) | `dispersion_ha` | `-0.0003594686` | `-0.0003594686` | `0.000e0` | `1.0e-9` | **PASS** |
| `benzene_pbe0_d3bj_disp` | D3BJ | benzene | 6-31G(d) (`cartesian`) | `dispersion_ha` | `-0.0093581680` | `-0.0093581680` | `1.735e-18` | `1.0e-9` | **PASS** |
| `h2o_blyp_d3bj_disp` | D3BJ | h2o | 6-31G(d) (`cartesian`) | `dispersion_ha` | `-0.0007192210` | `-0.0007192210` | `0.000e0` | `1.0e-9` | **PASS** |
| `h2o_tpss_d3bj_disp` | D3BJ | h2o | 6-31G(d) (`cartesian`) | `dispersion_ha` | `-0.0004204431` | `-0.0004204431` | `0.000e0` | `1.0e-9` | **PASS** |
| `h2o_b3lyp_d3zero_disp` | D3ZERO | h2o | 6-31G(d) (`cartesian`) | `dispersion_ha` | `-0.0000078836` | `-0.0000078836` | `0.000e0` | `1.0e-9` | **PASS** |
| `h2o_pbe0_d3zero_disp` | D3ZERO | h2o | 6-31G(d) (`cartesian`) | `dispersion_ha` | `-0.0000043454` | `-0.0000043454` | `0.000e0` | `1.0e-9` | **PASS** |
| `benzene_b3lyp_d3bj_atm_disp` | D3BJ_ATM | benzene | 6-31G(d) (`cartesian`) | `dispersion_ha` | `-0.0188979455` | `-0.0188979455` | `0.000e0` | `1.0e-9` | **PASS** |
| `h2o_b3lyp_d3bj_tot` | D3BJ | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.4093037532` | `-76.4093037532` | `1.265e-12` | `1.0e-8` | **PASS** |
| `h2o_b3lyp_d3bj_disp_grad` | D3BJ | h2o | 6-31G(d) (`cartesian`) | `dispersion_grad_max_ha_bohr` | `0.0000023345` | `0.0000023345` | `8.105e-15` | `1.0e-9` | **PASS** |
| `h2o_rhf_631gd_cpcm_water` | CPCM | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.0221214103` | `-76.0220985273` | `2.288e-5` | `3.0e-4` | **PASS** |
| `h2o_rhf_631gd_iefpcm_water` | IEFPCM | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.0220484745` | `-76.0220256460` | `2.283e-5` | `3.0e-4` | **PASS** |
| `h2o_rhf_631gd_cosmo_water` | COSMO | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.0220404760` | `-76.0220177687` | `2.271e-5` | `3.0e-4` | **PASS** |
| `h2o_b3lyp_def2svp_cpcm_water` | CPCM | h2o | def2-SVP (`spherical`) | `energy_ha` | `-76.3673766539` | `-76.3673606677` | `1.599e-5` | `3.0e-4` | **PASS** |
| `h2o_rhf_631gd_cpcm_chloroform` | CPCM | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.0195911380` | `-76.0195736394` | `1.750e-5` | `3.0e-4` | **PASS** |
| `nh3_rhf_631gd_cpcm_water` | CPCM | nh3 | 6-31G(d) (`cartesian`) | `energy_ha` | `-56.1931796539` | `-56.1931671135` | `1.254e-5` | `3.0e-4` | **PASS** |
| `methanol_b3lyp_def2svp_iefpcm_water` | IEFPCM | methanol | def2-SVP (`spherical`) | `energy_ha` | `-115.6341566197` | `-115.6341402712` | `1.635e-5` | `3.0e-4` | **PASS** |
| `formamide_rhf_631gd_cpcm_chloroform` | CPCM | formamide | 6-31G(d) (`cartesian`) | `energy_ha` | `-168.9147469750` | `-168.9147061638` | `4.081e-5` | `3.0e-4` | **PASS** |
| `na_plus_rhf_631gd_cpcm_water` | CPCM | na_plus | 6-31G(d) (`cartesian`) | `energy_ha` | `-161.7551815263` | `-161.7551815321` | `5.767e-9` | `3.0e-4` | **PASS** |
| `cl_minus_rhf_631gd_cpcm_water` | CPCM | cl_minus | 6-31G(d) (`cartesian`) | `energy_ha` | `-459.6460067112` | `-459.6459431509` | `6.356e-5` | `3.0e-4` | **PASS** |
| `h2o_rhf_631gd_nmr` | HF GIAO NMR | h2o | 6-31G(d) (`cartesian`) | `nmr_iso_ppm` | `[328.95, 31.83, 31.83]` | `[328.95, 31.83, 31.83]` | `5.308e-6` | `5.0e-2` | **PASS** |
| `h2o_rhf_def2svp_nmr` | HF GIAO NMR | h2o | def2-SVP (`spherical`) | `nmr_iso_ppm` | `[347.71, 31.18, 31.18]` | `[347.71, 31.18, 31.18]` | `6.203e-6` | `5.0e-2` | **PASS** |
| `h2o_rhf_def2tzvp_nmr` | HF GIAO NMR | h2o | def2-TZVP (`spherical`) | `nmr_iso_ppm` | `[332.14, 31.22, 31.22]` | `[332.14, 31.22, 31.22]` | `7.269e-7` | `5.0e-2` | **PASS** |
| `h2o_rhf_ccpvtz_nmr` | HF GIAO NMR | h2o | cc-pVTZ (`spherical`) | `nmr_iso_ppm` | `[335.35, 30.81, 30.81]` | `[335.35, 30.81, 30.81]` | `9.232e-8` | `5.0e-2` | **PASS** |
| `ch4_rhf_631gd_nmr` | HF GIAO NMR | ch4 | 6-31G(d) (`cartesian`) | `nmr_iso_ppm` | `[199.82, 32.18, 32.18, 32.18, 32.18]` | `[199.82, 32.18, 32.18, 32.18, 32.18]` | `1.156e-7` | `5.0e-2` | **PASS** |
| `ch4_rhf_def2svp_nmr` | HF GIAO NMR | ch4 | def2-SVP (`spherical`) | `nmr_iso_ppm` | `[201.29, 31.60, 31.60, 31.60, 31.60]` | `[201.29, 31.60, 31.60, 31.60, 31.60]` | `7.606e-7` | `5.0e-2` | **PASS** |
| `ch4_rhf_def2tzvp_nmr` | HF GIAO NMR | ch4 | def2-TZVP (`spherical`) | `nmr_iso_ppm` | `[194.79, 31.72, 31.72, 31.72, 31.72]` | `[194.79, 31.72, 31.72, 31.72, 31.72]` | `1.729e-7` | `5.0e-2` | **PASS** |
| `ch4_rhf_ccpvtz_nmr` | HF GIAO NMR | ch4 | cc-pVTZ (`spherical`) | `nmr_iso_ppm` | `[195.93, 31.50, 31.50, 31.50, 31.50]` | `[195.93, 31.50, 31.50, 31.50, 31.50]` | `1.717e-7` | `5.0e-2` | **PASS** |
| `nh3_rhf_631gd_nmr` | HF GIAO NMR | nh3 | 6-31G(d) (`cartesian`) | `nmr_iso_ppm` | `[261.75, 32.71, 32.71, 32.71]` | `[261.75, 32.71, 32.71, 32.71]` | `1.821e-6` | `5.0e-2` | **PASS** |
| `nh3_rhf_def2svp_nmr` | HF GIAO NMR | nh3 | def2-SVP (`spherical`) | `nmr_iso_ppm` | `[272.47, 31.93, 31.93, 31.93]` | `[272.47, 31.93, 31.93, 31.93]` | `4.848e-6` | `5.0e-2` | **PASS** |
| `nh3_rhf_def2tzvp_nmr` | HF GIAO NMR | nh3 | def2-TZVP (`spherical`) | `nmr_iso_ppm` | `[264.18, 32.00, 32.00, 32.00]` | `[264.18, 32.00, 32.00, 32.00]` | `1.062e-6` | `5.0e-2` | **PASS** |
| `nh3_rhf_ccpvtz_nmr` | HF GIAO NMR | nh3 | cc-pVTZ (`spherical`) | `nmr_iso_ppm` | `[266.53, 31.70, 31.70, 31.70]` | `[266.53, 31.70, 31.70, 31.70]` | `1.119e-6` | `5.0e-2` | **PASS** |
| `hf_rhf_631gd_nmr` | HF GIAO NMR | hf | 6-31G(d) (`cartesian`) | `nmr_iso_ppm` | `[29.36, 417.91]` | `[29.36, 417.91]` | `2.116e-6` | `5.0e-2` | **PASS** |
| `hf_rhf_def2svp_nmr` | HF GIAO NMR | hf | def2-SVP (`spherical`) | `nmr_iso_ppm` | `[29.07, 426.97]` | `[29.07, 426.97]` | `2.104e-6` | `5.0e-2` | **PASS** |
| `hf_rhf_def2tzvp_nmr` | HF GIAO NMR | hf | def2-TZVP (`spherical`) | `nmr_iso_ppm` | `[28.87, 415.08]` | `[28.87, 415.08]` | `6.385e-6` | `5.0e-2` | **PASS** |
| `hf_rhf_ccpvtz_nmr` | HF GIAO NMR | hf | cc-pVTZ (`spherical`) | `nmr_iso_ppm` | `[28.44, 415.37]` | `[28.44, 415.37]` | `1.887e-6` | `5.0e-2` | **PASS** |
| `co_rhf_631gd_nmr` | HF GIAO NMR | co | 6-31G(d) (`cartesian`) | `nmr_iso_ppm` | `[1.68, -51.48]` | `[1.68, -51.48]` | `1.826e-6` | `5.0e-2` | **PASS** |
| `co_rhf_def2svp_nmr` | HF GIAO NMR | co | def2-SVP (`spherical`) | `nmr_iso_ppm` | `[-4.64, -52.42]` | `[-4.64, -52.42]` | `2.271e-6` | `5.0e-2` | **PASS** |
| `c2h4_rhf_631gd_nmr` | HF GIAO NMR | c2h4 | 6-31G(d) (`cartesian`) | `nmr_iso_ppm` | `[76.11, 76.11, 26.88, 26.88, 26.88, 26.88]` | `[76.11, 76.11, 26.88, 26.88, 26.88, 26.88]` | `3.222e-7` | `5.0e-2` | **PASS** |
| `c2h4_rhf_def2svp_nmr` | HF GIAO NMR | c2h4 | def2-SVP (`spherical`) | `nmr_iso_ppm` | `[72.52, 72.52, 26.38, 26.38, 26.38, 26.38]` | `[72.52, 72.52, 26.38, 26.38, 26.38, 26.38]` | `1.017e-7` | `5.0e-2` | **PASS** |
| `h2o_b3lyp_def2svp_nmr` | DFT GIAO NMR | h2o | def2-SVP (`spherical`) | `nmr_iso_ppm` | `[344.84, 31.73, 31.73]` | `[344.84, 31.73, 31.73] (max_deig=1.720e-6)` | `1.293e-6` | `5.0e-2` | **PASS** |
| `h2o_b3lyp_def2tzvp_nmr` | DFT GIAO NMR | h2o | def2-TZVP (`spherical`) | `nmr_iso_ppm` | `[333.32, 31.86, 31.86]` | `[333.32, 31.86, 31.86] (max_deig=4.235e-6)` | `3.873e-6` | `5.0e-2` | **PASS** |
| `ch4_b3lyp_def2svp_nmr` | DFT GIAO NMR | ch4 | def2-SVP (`spherical`) | `nmr_iso_ppm` | `[195.56, 31.43, 31.43, 31.43, 31.43]` | `[195.56, 31.43, 31.43, 31.43, 31.43] (max_deig=3.678e-7)` | `3.678e-7` | `5.0e-2` | **PASS** |
| `ch4_b3lyp_def2tzvp_nmr` | DFT GIAO NMR | ch4 | def2-TZVP (`spherical`) | `nmr_iso_ppm` | `[190.23, 31.70, 31.70, 31.70, 31.70]` | `[190.23, 31.70, 31.70, 31.70, 31.70] (max_deig=1.762e-6)` | `1.762e-6` | `5.0e-2` | **PASS** |
| `nh3_b3lyp_def2svp_nmr` | DFT GIAO NMR | nh3 | def2-SVP (`spherical`) | `nmr_iso_ppm` | `[268.53, 32.02, 32.02, 32.02]` | `[268.53, 32.02, 32.02, 32.02] (max_deig=6.215e-7)` | `2.646e-7` | `5.0e-2` | **PASS** |
| `nh3_b3lyp_def2tzvp_nmr` | DFT GIAO NMR | nh3 | def2-TZVP (`spherical`) | `nmr_iso_ppm` | `[263.90, 32.23, 32.23, 32.23]` | `[263.90, 32.23, 32.23, 32.23] (max_deig=1.132e-6)` | `4.593e-7` | `5.0e-2` | **PASS** |
| `hf_b3lyp_def2svp_nmr` | DFT GIAO NMR | hf | def2-SVP (`spherical`) | `nmr_iso_ppm` | `[30.30, 422.29]` | `[30.30, 422.29] (max_deig=5.639e-6)` | `3.882e-6` | `5.0e-2` | **PASS** |
| `hf_b3lyp_def2tzvp_nmr` | DFT GIAO NMR | hf | def2-TZVP (`spherical`) | `nmr_iso_ppm` | `[30.19, 412.80]` | `[30.19, 412.80] (max_deig=1.446e-6)` | `1.095e-6` | `5.0e-2` | **PASS** |
| `co_b3lyp_def2svp_nmr` | DFT GIAO NMR | co | def2-SVP (`spherical`) | `nmr_iso_ppm` | `[9.25, -42.75]` | `[9.25, -42.75] (max_deig=1.197e-6)` | `7.124e-7` | `5.0e-2` | **PASS** |
| `c2h4_b3lyp_def2svp_nmr` | DFT GIAO NMR | c2h4 | def2-SVP (`spherical`) | `nmr_iso_ppm` | `[67.81, 67.81, 26.03, 26.03, 26.03, 26.03]` | `[67.81, 67.81, 26.03, 26.03, 26.03, 26.03] (max_deig=3.064e-7)` | `1.902e-7` | `5.0e-2` | **PASS** |
| `h2o_pbe_def2svp_nmr` | DFT GIAO NMR | h2o | def2-SVP (`spherical`) | `nmr_iso_ppm` | `[343.98, 31.94, 31.94]` | `[343.98, 31.94, 31.94] (max_deig=9.999e-7)` | `6.570e-7` | `5.0e-2` | **PASS** |
| `h2o_pbe_def2tzvp_nmr` | DFT GIAO NMR | h2o | def2-TZVP (`spherical`) | `nmr_iso_ppm` | `[335.41, 32.03, 32.03]` | `[335.41, 32.03, 32.03] (max_deig=5.211e-7)` | `4.566e-7` | `5.0e-2` | **PASS** |
| `ch4_pbe_def2svp_nmr` | DFT GIAO NMR | ch4 | def2-SVP (`spherical`) | `nmr_iso_ppm` | `[196.77, 31.38, 31.38, 31.38, 31.38]` | `[196.77, 31.38, 31.38, 31.38, 31.38] (max_deig=5.014e-7)` | `5.014e-7` | `5.0e-2` | **PASS** |
| `ch4_pbe_def2tzvp_nmr` | DFT GIAO NMR | ch4 | def2-TZVP (`spherical`) | `nmr_iso_ppm` | `[192.43, 31.63, 31.63, 31.63, 31.63]` | `[192.43, 31.63, 31.63, 31.63, 31.63] (max_deig=2.449e-6)` | `2.449e-6` | `5.0e-2` | **PASS** |
| `nh3_pbe_def2svp_nmr` | DFT GIAO NMR | nh3 | def2-SVP (`spherical`) | `nmr_iso_ppm` | `[269.07, 32.06, 32.06, 32.06]` | `[269.07, 32.06, 32.06, 32.06] (max_deig=2.440e-6)` | `1.316e-6` | `5.0e-2` | **PASS** |
| `nh3_pbe_def2tzvp_nmr` | DFT GIAO NMR | nh3 | def2-TZVP (`spherical`) | `nmr_iso_ppm` | `[266.75, 32.25, 32.25, 32.25]` | `[266.75, 32.25, 32.25, 32.25] (max_deig=4.623e-6)` | `2.537e-6` | `5.0e-2` | **PASS** |
| `hf_pbe_def2svp_nmr` | DFT GIAO NMR | hf | def2-SVP (`spherical`) | `nmr_iso_ppm` | `[30.77, 420.28]` | `[30.77, 420.28] (max_deig=4.045e-7)` | `2.066e-7` | `5.0e-2` | **PASS** |
| `hf_pbe_def2tzvp_nmr` | DFT GIAO NMR | hf | def2-TZVP (`spherical`) | `nmr_iso_ppm` | `[30.61, 412.53]` | `[30.61, 412.53] (max_deig=1.826e-6)` | `1.317e-6` | `5.0e-2` | **PASS** |
| `co_pbe_def2svp_nmr` | DFT GIAO NMR | co | def2-SVP (`spherical`) | `nmr_iso_ppm` | `[13.99, -40.68]` | `[13.99, -40.68] (max_deig=4.731e-7)` | `3.268e-7` | `5.0e-2` | **PASS** |
| `c2h4_pbe_def2svp_nmr` | DFT GIAO NMR | c2h4 | def2-SVP (`spherical`) | `nmr_iso_ppm` | `[68.41, 68.41, 25.77, 25.77, 25.77, 25.77]` | `[68.41, 68.41, 25.77, 25.77, 25.77, 25.77] (max_deig=8.285e-7)` | `2.895e-7` | `5.0e-2` | **PASS** |
| `h2o_svwn5_def2svp_nmr` | DFT GIAO NMR | h2o | def2-SVP (`spherical`) | `nmr_iso_ppm` | `[351.97, 31.45, 31.45]` | `[351.97, 31.45, 31.45] (max_deig=2.405e-7)` | `1.443e-7` | `5.0e-2` | **PASS** |
| `ch4_svwn5_def2svp_nmr` | DFT GIAO NMR | ch4 | def2-SVP (`spherical`) | `nmr_iso_ppm` | `[200.46, 31.12, 31.12, 31.12, 31.12]` | `[200.46, 31.12, 31.12, 31.12, 31.12] (max_deig=1.075e-6)` | `1.075e-6` | `5.0e-2` | **PASS** |
| `h2o_blyp_def2svp_nmr` | DFT GIAO NMR | h2o | def2-SVP (`spherical`) | `nmr_iso_ppm` | `[342.91, 31.99, 31.99]` | `[342.91, 31.99, 31.99] (max_deig=2.498e-6)` | `1.679e-6` | `5.0e-2` | **PASS** |
| `ch4_blyp_def2svp_nmr` | DFT GIAO NMR | ch4 | def2-SVP (`spherical`) | `nmr_iso_ppm` | `[193.11, 31.43, 31.43, 31.43, 31.43]` | `[193.11, 31.43, 31.43, 31.43, 31.43] (max_deig=4.127e-7)` | `4.127e-7` | `5.0e-2` | **PASS** |
| `h2o_pbe0_def2svp_nmr` | DFT GIAO NMR | h2o | def2-SVP (`spherical`) | `nmr_iso_ppm` | `[345.65, 31.66, 31.66]` | `[345.65, 31.66, 31.66] (max_deig=2.450e-6)` | `1.479e-6` | `5.0e-2` | **PASS** |
| `ch4_pbe0_def2svp_nmr` | DFT GIAO NMR | ch4 | def2-SVP (`spherical`) | `nmr_iso_ppm` | `[199.16, 31.39, 31.39, 31.39, 31.39]` | `[199.16, 31.39, 31.39, 31.39, 31.39] (max_deig=1.070e-6)` | `1.070e-6` | `5.0e-2` | **PASS** |
| `h2o_rhf_def2svp_rijk` | RI-JK | h2o | def2-SVP (`spherical`) | `energy_ha` | `-75.9609292849` | `-75.9609292849` | `3.823e-12` | `1.0e-7` | **PASS** |
| `h2o_pbe_def2svp_rij` | RI-J | h2o | def2-SVP (`spherical`) | `energy_ha` | `-76.2720261603` | `-76.2720261603` | `8.129e-12` | `1.0e-7` | **PASS** |
| `h2o_b3lyp_def2tzvp_rijk` | RI-JK | h2o | def2-TZVP (`spherical`) | `energy_ha` | `-76.4629573824` | `-76.4629573824` | `5.755e-12` | `1.0e-7` | **PASS** |
| `h2o_mp2_def2svp_rimp2` | RI-MP2 | h2o | def2-SVP (`spherical`) | `energy_ha` | `-76.1644966762` | `-76.1644966761` | `7.718e-11` | `1.0e-7` | **PASS** |
| `h2o_scan_def2svp` | libxc | h2o | def2-SVP (`spherical`) | `energy_ha` | `-76.3273473469` | `-76.3273473469` | `5.684e-14` | `1.0e-7` | **PASS** |
| `ch3_scan_def2svp` | libxc | ch3 | def2-SVP (`spherical`) | `energy_ha` | `-39.7868903677` | `-39.7868903677` | `1.371e-12` | `1.0e-7` | **PASS** |
| `h2o_r2scan_def2svp` | libxc | h2o | def2-SVP (`spherical`) | `energy_ha` | `-76.3173104977` | `-76.3173104977` | `8.953e-13` | `1.0e-7` | **PASS** |
| `ch3_r2scan_def2svp` | libxc | ch3 | def2-SVP (`spherical`) | `energy_ha` | `-39.7802837183` | `-39.7802837183` | `5.045e-13` | `1.0e-7` | **PASS** |
| `h2o_cam_b3lyp_def2svp` | libxc | h2o | def2-SVP (`spherical`) | `energy_ha` | `-76.3297580043` | `-76.3297580043` | `7.248e-13` | `1.0e-7` | **PASS** |
| `ch3_cam_b3lyp_def2svp` | libxc | ch3 | def2-SVP (`spherical`) | `energy_ha` | `-39.7779019811` | `-39.7779019811` | `1.130e-12` | `1.0e-7` | **PASS** |
| `h2o_wb97x_def2svp` | libxc | h2o | def2-SVP (`spherical`) | `energy_ha` | `-76.3376874520` | `-76.3376874520` | `8.100e-13` | `1.0e-7` | **PASS** |
| `ch3_wb97x_def2svp` | libxc | ch3 | def2-SVP (`spherical`) | `energy_ha` | `-39.7909189685` | `-39.7909189685` | `6.963e-13` | `1.0e-7` | **PASS** |
| `h2o_revpbe_def2svp` | libxc | h2o | def2-SVP (`spherical`) | `energy_ha` | `-76.3327173983` | `-76.3327173983` | `1.918e-12` | `1.0e-7` | **PASS** |
| `ch3_revpbe_def2svp` | libxc | ch3 | def2-SVP (`spherical`) | `energy_ha` | `-39.7938164984` | `-39.7938164984` | `2.437e-12` | `1.0e-7` | **PASS** |
| `h2o_m06l_def2svp` | libxc | h2o | def2-SVP (`spherical`) | `energy_ha` | `-76.3499152392` | `-76.3499152392` | `5.542e-13` | `1.0e-7` | **PASS** |
| `ch3_m06l_def2svp` | libxc | ch3 | def2-SVP (`spherical`) | `energy_ha` | `-39.7967476421` | `-39.7967476421` | `8.455e-13` | `1.0e-7` | **PASS** |
| `h2o_b3lyp_d4_disp` | D4 | h2o | 6-31G(d) (`cartesian`) | `dispersion_ha` | `-0.0003094967` | `-0.0003094967` | `2.168e-19` | `1.0e-9` | **PASS** |
| `benzene_b3lyp_d4_disp` | D4 | benzene | 6-31G(d) (`cartesian`) | `dispersion_ha` | `-0.0173230987` | `-0.0173230987` | `0.000e0` | `1.0e-9` | **PASS** |
| `h2o_pbe_d4_disp` | D4 | h2o | 6-31G(d) (`cartesian`) | `dispersion_ha` | `-0.0001952999` | `-0.0001952999` | `1.084e-19` | `1.0e-9` | **PASS** |
| `h2o_r2scan_d4_disp` | D4 | h2o | def2-SVP (`spherical`) | `dispersion_ha` | `-0.0000467398` | `-0.0000467398` | `3.388e-20` | `1.0e-9` | **PASS** |
| `h2o_b3lyp_d4_2b_disp` | D4_2B | h2o | 6-31G(d) (`cartesian`) | `dispersion_ha` | `-0.0003094967` | `-0.0003094967` | `1.626e-19` | `1.0e-9` | **PASS** |
| `h2o_b3lyp_d4_disp_grad` | D4 | h2o | 6-31G(d) (`cartesian`) | `dispersion_grad_max_ha_bohr` | `0.0000930543` | `0.0000930543` | `5.051e-15` | `1.0e-9` | **PASS** |
| `oh_minus_pbe_d4_disp` | D4 | oh_minus | 6-31G(d) (`cartesian`) | `dispersion_ha` | `-0.0001693054` | `-0.0001693054` | `1.355e-19` | `1.0e-9` | **PASS** |
| `h2o_cis_def2svp` | CIS | h2o | def2-SVP (`spherical`) | `excitation_energies_ha` | `[0.341696, 0.406927, 0.435645, 0.501319, 0.554369]` | `[0.341696, 0.406927, 0.435645, 0.501319, 0.554369]` | `5.561e-9` | `1.0e-6` | **PASS** |
| `ch2o_cis_def2svp` | CIS | ch2o | def2-SVP (`spherical`) | `excitation_energies_ha` | `[0.168883, 0.364412, 0.378119, 0.393706, 0.428947]` | `[0.168883, 0.364412, 0.378119, 0.393706, 0.428947]` | `6.533e-9` | `1.0e-6` | **PASS** |
| `h2o_b3lyp_tda_def2svp` | TD-DFT | h2o | def2-SVP (`spherical`) | `excitation_energies_ha` | `[0.280284, 0.350339, 0.364987, 0.438960, 0.515326]` | `[0.280284, 0.350339, 0.364987, 0.438960, 0.515326]` | `2.337e-8` | `1.0e-6` | **PASS** |
| `ch2o_b3lyp_tda_def2svp` | TD-DFT | ch2o | def2-SVP (`spherical`) | `excitation_energies_ha` | `[0.148422, 0.303950, 0.337654, 0.357301, 0.379188]` | `[0.148422, 0.303950, 0.337654, 0.357301, 0.379188]` | `2.564e-9` | `1.0e-6` | **PASS** |
| `h2o_b3lyp_td_def2svp` | TD-DFT | h2o | def2-SVP (`spherical`) | `excitation_energies_ha` | `[0.279235, 0.350122, 0.362695, 0.437089, 0.513927]` | `[0.279235, 0.350122, 0.362695, 0.437089, 0.513927]` | `2.335e-8` | `1.0e-6` | **PASS** |
| `ch2o_b3lyp_td_def2svp` | TD-DFT | ch2o | def2-SVP (`spherical`) | `excitation_energies_ha` | `[0.147580, 0.302839, 0.334510, 0.350317, 0.378777]` | `[0.147580, 0.302839, 0.334510, 0.350317, 0.378777]` | `2.566e-9` | `1.0e-6` | **PASS** |
| `h2o_pbe0_tda_def2svp` | TD-DFT | h2o | def2-SVP (`spherical`) | `excitation_energies_ha` | `[0.293727, 0.363978, 0.379758, 0.453860, 0.526870]` | `[0.293727, 0.363978, 0.379758, 0.453860, 0.526870]` | `1.888e-8` | `1.0e-6` | **PASS** |
| `ch2o_pbe0_tda_def2svp` | TD-DFT | ch2o | def2-SVP (`spherical`) | `excitation_energies_ha` | `[0.148534, 0.315157, 0.340718, 0.366376, 0.382900]` | `[0.148534, 0.315157, 0.340718, 0.366376, 0.382900]` | `4.739e-9` | `1.0e-6` | **PASS** |
| `h2o_pbe0_td_def2svp` | TD-DFT | h2o | def2-SVP (`spherical`) | `excitation_energies_ha` | `[0.292702, 0.363691, 0.377551, 0.451910, 0.525566]` | `[0.292702, 0.363691, 0.377551, 0.451910, 0.525566]` | `1.885e-8` | `1.0e-6` | **PASS** |
| `ch2o_pbe0_td_def2svp` | TD-DFT | ch2o | def2-SVP (`spherical`) | `excitation_energies_ha` | `[0.147452, 0.314007, 0.337464, 0.357663, 0.382407]` | `[0.147452, 0.314007, 0.337464, 0.357663, 0.382407]` | `4.740e-9` | `1.0e-6` | **PASS** |
| `h2o_hf_sto3g_opt_geom` | Opt | h2o | STO-3G (`cartesian`) | `opt_energy_ha` | `-74.9659011864` | `-74.9659011918` | `5.370e-9` | `1.0e-6` | **PASS** |
| `ch2o_hf_sto3g_opt_geom` | Opt | ch2o | STO-3G (`cartesian`) | `opt_energy_ha` | `-112.3543471204` | `-112.3543471165` | `3.891e-9` | `1.0e-6` | **PASS** |
| `c2h6_hf_sto3g_opt_geom` | Opt=Tight | c2h6 | STO-3G (`cartesian`) | `opt_energy_ha` | `-78.3061796288` | `-78.3061796477` | `1.884e-8` | `1.0e-7` | **PASS** |
| `h2o_hf_sto3g_thermo` | Freq | h2o | STO-3G (`cartesian`) | `zpe_ha` | `0.02579310` | `0.02579301` | `8.833e-8` | `1.0e-5` | **PASS** |
| `h2o_wb97xd_631gd_psi4_total` | wB97X-D | h2o | 6-31G(d) (`cartesian`) | `energy_ha` | `-76.3870180892` | `-76.3869912683` | `2.682e-5` | `1.0e-8` | **KNOWN_MISMATCH** |
| `ch3_wb97xd_631gd_psi4_total` | wB97X-D | ch3 | 6-31G(d) (`cartesian`) | `energy_ha` | `-39.8200336279` | `-39.8197750735` | `2.586e-4` | `1.0e-8` | **KNOWN_MISMATCH** |
| `h2o_wb97xd_631gd_psi4_disp` | wB97X-D | h2o | 6-31G(d) (`cartesian`) | `wb97xd_dispersion_ha` | `pending` | `not run` | `-` | `1.0e-9` | **PENDING_REF** |
| `ch3_wb97xd_631gd_psi4_disp` | wB97X-D | ch3 | 6-31G(d) (`cartesian`) | `wb97xd_dispersion_ha` | `pending` | `not run` | `-` | `1.0e-9` | **PENDING_REF** |
| `glycine_wb97xd_631gd_psi4_disp` | wB97X-D | glycine | 6-31G(d) (`cartesian`) | `wb97xd_dispersion_ha` | `pending` | `not run` | `-` | `1.0e-9` | **PENDING_REF** |
