# Calistra Spherical Codes & Projective Codes Proof Pack

Zero-trust, 106-bit Double-Double Interval (`DDI`) certified strict improvements over live public records at [spherical-codes.org](https://spherical-codes.org) (maintained by Henry Cohn et al.), plus certified 3-point semidefinite programming (`BV3-CLR`) upper bounds on $M(n, \theta)$.

## Summary

- **74 certified strict spherical code world records** across **25 dimensions** (`n = 4, 7, 8, 9`, and all **21 consecutive dimensions `n = 12..32`**), covering up to **`N = 1024` points** and **`27,367` active contact edges**.
- **Headline highlights:**
  - `n = 15, N = 1003`: `0.44861513733963898` vs `0.450175634782` (**`Δ = -1.560e-03`**, `5,124` active edges)
  - `n = 14, N = 1022`: `0.45579825870629154` vs `0.456882614962` (**`Δ = -1.084e-03`**, **`27,367` active edges** — closed **100.000000%** of the gap onto the live `N = 1021` crystal `0.455798258707`, within `2.56e-15` with 30 zero-degree rattler holes)
  - `n = 15, N = 1004`: `0.44938396487691268` vs `0.450175634782` (**`Δ = -7.917e-04`**)
  - `n = 15, N = 1008`: `0.45045999857704799` vs `0.451228670210` (**`Δ = -7.687e-04`**, `7,373` active edges — `105.8%` past live `N = 1007`/`1006` plateau `0.450501883198`)
  - **21 consecutive 15D records `n = 15, N = 1002..1022`** (plus `N = 998, 999, 1000`), spanning right up to the exact `5/11` rational algebraic code cusp at `N = 1023..1024` (`45,117` contact edges).
  - `n = 14, N = 1023` (`Δ = -2.107e-04`) and `n = 14, N = 1024` (`Δ = -1.474e-05`).
  - `n = 27, N = 1001` (`Δ = -2.806e-04`) and `n = 27, N = 972` (`Δ = -1.706e-04`, `17,727` active edges, `0` zero-degree rattlers).
- **Zero-trust standalone verification:** Every `.csc1` certificate stores exact IEEE-754 hex-float Double-Double coordinates (`h`, `l`) and is verified independently by [`spherical_code_c11_verifier.c`](spherical_code_c11_verifier.c) — strict ISO C11 (`-std=c11 -pedantic-errors -Wall -Wextra -Werror`), **zero `-lm`**, zero `strtod`, zero `fesetround`, zero FMA assumptions, `3/3` exact soundness controls (12-point icosahedron on $S^2$, 240-point $E_8$ root system on $S^7$, 6-line equiangular code in $\mathbb{RP}^2$), and `4/4` active tamper-rejection checks.
- **Threshold discipline:** Every claimed record beats the live `https://spherical-codes.org/code/<n>/<N>` 12-decimal rounded upper bound strictly by at least `1.0e-11` (`≥ 10×` the 12-digit rounding quantum), using rigorous outward-rounded 106-bit `DDI` enclosures (`rad ~ 1e-33`–`1e-37`).
- **6 certified `BV3-CLR` 3-point SDP upper bounds** (`deg = 10`, in [`bv3_upper_bounds.txt`](bv3_upper_bounds.txt)): $M(4,\pi/3)\le 24$, $M(5,\pi/3)\le 45$, $M(6,\pi/3)\le 78$, $M(8,\pi/3)\le 240$, $M(4,\arccos(1/3))\le 15$, $M(5,\arccos(1/3))\le 23$.
- **Compute hardware:** Discovered and polished on NVIDIA H100 80GB HBM3 GPUs (`sm_90a` PTX multi-valley FIRE kernels with zero-spill register `dPad=4/8/12/16` + zero-local-read 4-way unrolled shared-memory dot loops for `d=17..32`) and AMD EPYC Zen 5 / x86-64 CPUs (`maxEdges = 40960` dual-simplex minimax SQP).

## Independent Verification (ISO C11, Zero Dependencies)

Compile [`spherical_code_c11_verifier.c`](spherical_code_c11_verifier.c) with any conforming ISO C11 compiler (`-std=c11 -O2 -pedantic-errors -Wall -Wextra -Werror`, no `-lm` required), then execute:

```sh
./spherical_code_c11_verifier --soundness-test --tamper-test --require-beat certs/*.csc1
sha256sum -c SHA256SUMS
```

Expected final line: `VERDICT: PASS (0 failures)`. See [`c11_verification_receipt.txt`](c11_verification_receipt.txt) for the full captured output.

## Certified Spherical Code World Records (74 Total)

Sorted by strict improvement `Δ = upper - table_baseline` (baselines verified live on 2026-12-09 UTC):

| # | Dim `n` | Points `N` | Certified Upper Bound (`max <x_i, x_j>`) | Live Table Baseline | Strict `Δ` | Active Edges | Zero-Deg Rattlers | Certificate |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | 15 | 1003 | `0.44861513733963898` | `0.450175634782` | `-1.560e-03` | 5124 | 81 | [`spherical_code_n15_N1003.csc1`](certs/spherical_code_n15_N1003.csc1) |
| 2 | 14 | 1022 | `0.45579825870629154` | `0.456882614962` | `-1.084e-03` | 27367 | 30 | [`spherical_code_n14_N1022.csc1`](certs/spherical_code_n14_N1022.csc1) |
| 3 | 15 | 1004 | `0.44938396487691268` | `0.450175634782` | `-7.917e-04` | 12 | 989 | [`spherical_code_n15_N1004.csc1`](certs/spherical_code_n15_N1004.csc1) |
| 4 | 15 | 1008 | `0.45045999857704799` | `0.451228670210` | `-7.687e-04` | 7373 | 50 | [`spherical_code_n15_N1008.csc1`](certs/spherical_code_n15_N1008.csc1) |
| 5 | 15 | 1013 | `0.45241144273765227` | `0.453043314282` | `-6.319e-04` | 1 | 1011 | [`spherical_code_n15_N1013.csc1`](certs/spherical_code_n15_N1013.csc1) |
| 6 | 15 | 1011 | `0.45134520792650018` | `0.451893459402` | `-5.483e-04` | 1 | 1009 | [`spherical_code_n15_N1011.csc1`](certs/spherical_code_n15_N1011.csc1) |
| 7 | 15 | 1014 | `0.45251886988284062` | `0.453043314282` | `-5.244e-04` | 6596 | 68 | [`spherical_code_n15_N1014.csc1`](certs/spherical_code_n15_N1014.csc1) |
| 8 | 15 | 1017 | `0.45315430272192248` | `0.453635091433` | `-4.808e-04` | 7006 | 60 | [`spherical_code_n15_N1017.csc1`](certs/spherical_code_n15_N1017.csc1) |
| 9 | 15 | 1016 | `0.45293924462020663` | `0.453408487837` | `-4.692e-04` | 1 | 1014 | [`spherical_code_n15_N1016.csc1`](certs/spherical_code_n15_N1016.csc1) |
| 10 | 15 | 1009 | `0.45077204119225095` | `0.451241194693` | `-4.692e-04` | 7625 | 45 | [`spherical_code_n15_N1009.csc1`](certs/spherical_code_n15_N1009.csc1) |
| 11 | 15 | 1012 | `0.45161979241435884` | `0.452079908170` | `-4.601e-04` | 2 | 1008 | [`spherical_code_n15_N1012.csc1`](certs/spherical_code_n15_N1012.csc1) |
| 12 | 15 | 1010 | `0.45097263914554409` | `0.451337838865` | `-3.652e-04` | 7754 | 39 | [`spherical_code_n15_N1010.csc1`](certs/spherical_code_n15_N1010.csc1) |
| 13 | 15 | 1019 | `0.45355298978725067` | `0.453909159523` | `-3.562e-04` | 2 | 1015 | [`spherical_code_n15_N1019.csc1`](certs/spherical_code_n15_N1019.csc1) |
| 14 | 15 | 1015 | `0.4526949986317314` | `0.453043314282` | `-3.483e-04` | 8017 | 42 | [`spherical_code_n15_N1015.csc1`](certs/spherical_code_n15_N1015.csc1) |
| 15 | 15 | 1021 | `0.45388307011755896` | `0.454230486457` | `-3.474e-04` | 8040 | 48 | [`spherical_code_n15_N1021.csc1`](certs/spherical_code_n15_N1021.csc1) |
| 16 | 15 | 1022 | `0.4540586818792019` | `0.454369298275` | `-3.106e-04` | 1 | 1020 | [`spherical_code_n15_N1022.csc1`](certs/spherical_code_n15_N1022.csc1) |
| 17 | 15 | 1018 | `0.45333957525917129` | `0.453635091433` | `-2.955e-04` | 1 | 1016 | [`spherical_code_n15_N1018.csc1`](certs/spherical_code_n15_N1018.csc1) |
| 18 | 15 | 1020 | `0.45368408479362815` | `0.453974505741` | `-2.904e-04` | 1 | 1018 | [`spherical_code_n15_N1020.csc1`](certs/spherical_code_n15_N1020.csc1) |
| 19 | 27 | 1001 | `0.26028608472810322` | `0.260566716657` | `-2.806e-04` | 1 | 999 | [`spherical_code_n27_N1001.csc1`](certs/spherical_code_n27_N1001.csc1) |
| 20 | 15 | 1006 | `0.45024559454102786` | `0.450501883198` | `-2.563e-04` | 7614 | 38 | [`spherical_code_n15_N1006.csc1`](certs/spherical_code_n15_N1006.csc1) |
| 21 | 15 | 1005 | `0.44993061903053899` | `0.450175634782` | `-2.450e-04` | 6643 | 49 | [`spherical_code_n15_N1005.csc1`](certs/spherical_code_n15_N1005.csc1) |
| 22 | 14 | 1023 | `0.45667194134650863` | `0.456882614962` | `-2.107e-04` | 1 | 1021 | [`spherical_code_n14_N1023.csc1`](certs/spherical_code_n14_N1023.csc1) |
| 23 | 27 | 972 | `0.25125396730568589` | `0.251424528451` | `-1.706e-04` | 17727 | 0 | [`spherical_code_n27_N972.csc1`](certs/spherical_code_n27_N972.csc1) |
| 24 | 15 | 1007 | `0.4504113585009068` | `0.450501883198` | `-9.052e-05` | 7631 | 38 | [`spherical_code_n15_N1007.csc1`](certs/spherical_code_n15_N1007.csc1) |
| 25 | 14 | 1024 | `0.45757477875622232` | `0.457589517106` | `-1.474e-05` | 1 | 1022 | [`spherical_code_n14_N1024.csc1`](certs/spherical_code_n14_N1024.csc1) |
| 26 | 4 | 494 | `0.93163553738885019` | `0.931637578863` | `-2.041e-06` | 1217 | 37 | [`spherical_code_n4_N494.csc1`](certs/spherical_code_n4_N494.csc1) |
| 27 | 29 | 856 | `0.24877507204427102` | `0.248775912726` | `-8.407e-07` | 15702 | 1 | [`spherical_code_n29_N856.csc1`](certs/spherical_code_n29_N856.csc1) |
| 28 | 26 | 587 | `0.21977649594098531` | `0.219776977668` | `-4.817e-07` | 10057 | 7 | [`spherical_code_n26_N587.csc1`](certs/spherical_code_n26_N587.csc1) |
| 29 | 29 | 849 | `0.24862573388001852` | `0.248626180176` | `-4.463e-07` | 17055 | 0 | [`spherical_code_n29_N849.csc1`](certs/spherical_code_n29_N849.csc1) |
| 30 | 30 | 988 | `0.24936895166159312` | `0.249369318442` | `-3.668e-07` | 19030 | 0 | [`spherical_code_n30_N988.csc1`](certs/spherical_code_n30_N988.csc1) |
| 31 | 22 | 574 | `0.24866623537754565` | `0.248666568476` | `-3.331e-07` | 3955 | 29 | [`spherical_code_n22_N574.csc1`](certs/spherical_code_n22_N574.csc1) |
| 32 | 25 | 995 | `0.26736040540732048` | `0.267360702872` | `-2.975e-07` | 12011 | 63 | [`spherical_code_n25_N995.csc1`](certs/spherical_code_n25_N995.csc1) |
| 33 | 32 | 619 | `0.19977761587197429` | `0.199777880277` | `-2.644e-07` | 10127 | 0 | [`spherical_code_n32_N619.csc1`](certs/spherical_code_n32_N619.csc1) |
| 34 | 29 | 895 | `0.24933269139944284` | `0.249332915128` | `-2.237e-07` | 16916 | 0 | [`spherical_code_n29_N895.csc1`](certs/spherical_code_n29_N895.csc1) |
| 35 | 31 | 703 | `0.21905919634184678` | `0.219059419248` | `-2.229e-07` | 16084 | 0 | [`spherical_code_n31_N703.csc1`](certs/spherical_code_n31_N703.csc1) |
| 36 | 30 | 971 | `0.24921842467349273` | `0.249218628344` | `-2.037e-07` | 19952 | 0 | [`spherical_code_n30_N971.csc1`](certs/spherical_code_n30_N971.csc1) |
| 37 | 15 | 1000 | `0.44716823620203444` | `0.447168418115` | `-1.819e-07` | 7554 | 56 | [`spherical_code_n15_N1000.csc1`](certs/spherical_code_n15_N1000.csc1) |
| 38 | 29 | 880 | `0.2491473745009819` | `0.249147549176` | `-1.747e-07` | 18062 | 0 | [`spherical_code_n29_N880.csc1`](certs/spherical_code_n29_N880.csc1) |
| 39 | 30 | 824 | `0.24534560881366355` | `0.245345780096` | `-1.713e-07` | 19855 | 0 | [`spherical_code_n30_N824.csc1`](certs/spherical_code_n30_N824.csc1) |
| 40 | 23 | 602 | `0.24924305163041063` | `0.249243212631` | `-1.610e-07` | 8435 | 34 | [`spherical_code_n23_N602.csc1`](certs/spherical_code_n23_N602.csc1) |
| 41 | 30 | 984 | `0.24932507553452396` | `0.249325234104` | `-1.586e-07` | 20350 | 0 | [`spherical_code_n30_N984.csc1`](certs/spherical_code_n30_N984.csc1) |
| 42 | 21 | 622 | `0.26037375404483254` | `0.260373903279` | `-1.492e-07` | 4837 | 217 | [`spherical_code_n21_N622.csc1`](certs/spherical_code_n21_N622.csc1) |
| 43 | 16 | 792 | `0.40316535777494311` | `0.403165495190` | `-1.374e-07` | 5848 | 52 | [`spherical_code_n16_N792.csc1`](certs/spherical_code_n16_N792.csc1) |
| 44 | 7 | 748 | `0.74214330819265828` | `0.742143443826` | `-1.356e-07` | 2990 | 97 | [`spherical_code_n7_N748.csc1`](certs/spherical_code_n7_N748.csc1) |
| 45 | 15 | 998 | `0.44615982593730369` | `0.446159955034` | `-1.291e-07` | 8366 | 66 | [`spherical_code_n15_N998.csc1`](certs/spherical_code_n15_N998.csc1) |
| 46 | 14 | 664 | `0.44221579951084505` | `0.442215925827` | `-1.263e-07` | 6409 | 15 | [`spherical_code_n14_N664.csc1`](certs/spherical_code_n14_N664.csc1) |
| 47 | 17 | 789 | `0.37910503744560264` | `0.379105146475` | `-1.090e-07` | 8646 | 65 | [`spherical_code_n17_N789.csc1`](certs/spherical_code_n17_N789.csc1) |
| 48 | 15 | 1002 | `0.44797719934711377` | `0.447977304685` | `-1.053e-07` | 7024 | 67 | [`spherical_code_n15_N1002.csc1`](certs/spherical_code_n15_N1002.csc1) |
| 49 | 29 | 984 | `0.24999157189562293` | `0.249991669357` | `-9.746e-08` | 12302 | 8 | [`spherical_code_n29_N984.csc1`](certs/spherical_code_n29_N984.csc1) |
| 50 | 31 | 706 | `0.21976044079785825` | `0.219760517457` | `-7.666e-08` | 16865 | 0 | [`spherical_code_n31_N706.csc1`](certs/spherical_code_n31_N706.csc1) |
| 51 | 15 | 999 | `0.44673826039286108` | `0.446738303249` | `-4.286e-08` | 9665 | 62 | [`spherical_code_n15_N999.csc1`](certs/spherical_code_n15_N999.csc1) |
| 52 | 32 | 765 | `0.22558916089738976` | `0.225589184187` | `-2.329e-08` | 21021 | 0 | [`spherical_code_n32_N765.csc1`](certs/spherical_code_n32_N765.csc1) |
| 53 | 24 | 963 | `0.26909320617362675` | `0.269093225678` | `-1.950e-08` | 15274 | 64 | [`spherical_code_n24_N963.csc1`](certs/spherical_code_n24_N963.csc1) |
| 54 | 24 | 959 | `0.26668392519410949` | `0.266683930720` | `-5.526e-09` | 16244 | 31 | [`spherical_code_n24_N959.csc1`](certs/spherical_code_n24_N959.csc1) |
| 55 | 20 | 1008 | `0.31676201599144305` | `0.316762020826` | `-4.835e-09` | 13441 | 94 | [`spherical_code_n20_N1008.csc1`](certs/spherical_code_n20_N1008.csc1) |
| 56 | 18 | 577 | `0.33328709307189525` | `0.333287094729` | `-1.657e-09` | 6858 | 5 | [`spherical_code_n18_N577.csc1`](certs/spherical_code_n18_N577.csc1) |
| 57 | 25 | 983 | `0.26349053861967031` | `0.263490539827` | `-1.207e-09` | 17687 | 46 | [`spherical_code_n25_N983.csc1`](certs/spherical_code_n25_N983.csc1) |
| 58 | 18 | 578 | `0.33328770918596473` | `0.333287710228` | `-1.042e-09` | 6960 | 7 | [`spherical_code_n18_N578.csc1`](certs/spherical_code_n18_N578.csc1) |
| 59 | 14 | 376 | `0.3773505603158277` | `0.377350561147` | `-8.312e-10` | 3646 | 20 | [`spherical_code_n14_N376.csc1`](certs/spherical_code_n14_N376.csc1) |
| 60 | 28 | 677 | `0.23371069788526844` | `0.233710698645` | `-7.597e-10` | 14877 | 0 | [`spherical_code_n28_N677.csc1`](certs/spherical_code_n28_N677.csc1) |
| 61 | 21 | 627 | `0.26111964886133054` | `0.261119649206` | `-3.447e-10` | 7810 | 91 | [`spherical_code_n21_N627.csc1`](certs/spherical_code_n21_N627.csc1) |
| 62 | 14 | 383 | `0.37750970310086107` | `0.377509703439` | `-3.381e-10` | 6806 | 18 | [`spherical_code_n14_N383.csc1`](certs/spherical_code_n14_N383.csc1) |
| 63 | 15 | 523 | `0.39535423129871283` | `0.395354231618` | `-3.193e-10` | 15840 | 39 | [`spherical_code_n15_N523.csc1`](certs/spherical_code_n15_N523.csc1) |
| 64 | 8 | 300 | `0.58592484243289344` | `0.585924842666` | `-2.331e-10` | 1793 | 29 | [`spherical_code_n8_N300.csc1`](certs/spherical_code_n8_N300.csc1) |
| 65 | 13 | 309 | `0.3611064687256465` | `0.361106468820` | `-9.435e-11` | 3535 | 33 | [`spherical_code_n13_N309.csc1`](certs/spherical_code_n13_N309.csc1) |
| 66 | 9 | 613 | `0.60490640170060628` | `0.604906401786` | `-8.539e-11` | 3673 | 16 | [`spherical_code_n9_N613.csc1`](certs/spherical_code_n9_N613.csc1) |
| 67 | 12 | 539 | `0.48321460652084242` | `0.483214606577` | `-5.616e-11` | 5640 | 0 | [`spherical_code_n12_N539.csc1`](certs/spherical_code_n12_N539.csc1) |
| 68 | 7 | 722 | `0.74146875743914853` | `0.741468757495` | `-5.585e-11` | 3257 | 120 | [`spherical_code_n7_N722.csc1`](certs/spherical_code_n7_N722.csc1) |
| 69 | 19 | 661 | `0.31428191565748692` | `0.314281915700` | `-4.251e-11` | 10271 | 22 | [`spherical_code_n19_N661.csc1`](certs/spherical_code_n19_N661.csc1) |
| 70 | 7 | 651 | `0.72710355095724744` | `0.727103550977` | `-1.975e-11` | 3210 | 80 | [`spherical_code_n7_N651.csc1`](certs/spherical_code_n7_N651.csc1) |
| 71 | 24 | 569 | `0.23159822631599639` | `0.231598226332` | `-1.600e-11` | 10234 | 35 | [`spherical_code_n24_N569.csc1`](certs/spherical_code_n24_N569.csc1) |
| 72 | 12 | 1003 | `0.54688656243908118` | `0.546886562455` | `-1.592e-11` | 7953 | 16 | [`spherical_code_n12_N1003.csc1`](certs/spherical_code_n12_N1003.csc1) |
| 73 | 13 | 530 | `0.43423901489603861` | `0.434239014908` | `-1.196e-11` | 5274 | 12 | [`spherical_code_n13_N530.csc1`](certs/spherical_code_n13_N530.csc1) |
| 74 | 24 | 916 | `0.25642779715013075` | `0.256427797161` | `-1.087e-11` | 13973 | 57 | [`spherical_code_n24_N916.csc1`](certs/spherical_code_n24_N916.csc1) |
