# FLacc example data

Data of the case studies in the FLacc user guide and in `inst/scripts/` (`flacc_scripts()` lists the scripts).
Read them with `system.file("extdata", <file>, package = "FLacc")`.

| File | Case study | Source |
|---|---|---|
| `emperor.rds` | Emperor (data-moderate) | FLOSS reef operating model (simulated), inputs as R objects and the truth; `dev/guide_data.R` |
| `rabbitfish.rds` | Rabbitfish, 4 seasons (data-moderate) | FLOSS reef operating model (simulated); `dev/guide_data.R` |
| `snapper.rds` | Snapper, two sexes (data-moderate) | FLicc paper's two-sex snapper OM (FLOSS `om_sex()`, simulated); `dev/snapper_guide_data.R` |
| `ssdl_emperor/` | Emperor as SS-DL csv files (Input data) | the emperor data written with `write_ssdl()` |
| `sol_274/` | North Sea sole (age-based) | ICES sol.27.4 SS3 report; see its README |
| `her_2532/` | Central Baltic herring (age-based) | ICES her.27.25-2932 SS3 report; see its README |
| `phk_pac/` | Pacific hake (age-based) | SS3 report as in ss3diags2; see its README |
| `pra_3a4a/` | Northern shrimp *Pandalus borealis* (integrated) | ICES pra.27.3a4a SS3 report; see its README |
| `ank_78abd/` | Black-bellied anglerfish (integrated) | ICES ank.27.78abd SS3 report; see its README |

SS3 reports are `r4ss::SS_output()` lists saved as `.rds` (r4ss is not needed to read them).
