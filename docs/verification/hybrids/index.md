# Hybrids

The pieces of a hybrid scheme, verified one by one, then together in a solver: the sensors that decide where the
linear branch may be used, the central fluxes, and the junction of a central or linear flux with a nonlinear one
(H3).

| Case | Type | What it verifies |
|---|---|---|
| [H4 3-D sensors, KEEP-PE and hybrids with AMOS](./amos3d) | P, C | 3-D curved sharp-IB `seth_sensor_teno_5` rays, 3-D Ducros $\mathrm{SO}(3)$ invariance and shear-vs-shock selectivity, 3-D KEEP-PE orders 2–8 and KE/PE identities, and 3-D `seth_keep_pe6` + `seth_teno5_interp` Euler MMS hybrid (`SELAH` + `RUTH` + `AMOS`) |
| [H3 Hybrids in a solver](./harness) | P | the cost hybrid and the KEEP-PE hybrid in the 1-D Euler harness: smooth, junction, conservation, shocks |
| [H2 Central fluxes](./central) | P, C | the KEEP-PE fluxes of order 2 to 8: order, kinetic-energy identity, pressure equilibrium, bitwise equal to ADAM's former one; the Ducros sensors |
| [H1 Sensors](./sensors) | P | four published smoothness sensors against Li, Chen & Ren's (2022) static tests: the wavenumbers up to which each judges a sine smooth, and which faces of a jump between two sines each flags |
