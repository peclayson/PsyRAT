# Gamma analyses 15/16: the stage-5 program

`stage5_program.stan` and `stage5_program__threaded.stan` are the Stan programs that
analyses 15 and 16 emitted at the stage-5 qualification of 2026-11-15 (the four
two-occasion fits recorded in `documentation/gamma_dynamic_twofacet_validation_history.md`). They
are byte copies of the golden snapshots as they stood before the occasion-SD prior ruling of
2026-11-16.

They are kept so that later versions of the program can be tied back to the program that
produced the archived evidence. A test takes the collapsed program (next section), undoes
the lines by which the rulings of 2026-11-16 changed its text (the occasion-SD core; the
fixed centers that became data, with the sampled coefficient coordinates as deviations from
them), and compares the result with these files byte for byte. The density-identity
integration tests evaluate the stage-5 program, the collapsed program and `cell_program.stan`
against the same dense reference, the last one also with the earlier constants supplied as
data. Do not edit or regenerate them.

# Gamma analyses 15/16: the collapsed program

`collapsed_program.stan` and `collapsed_program__threaded.stan` are the collapsed Stan
program of analyses 15 and 16 under the default priors. The builder emitted it in November
2026, and until 2026-12-25 it wrote it as the input of a stage that rewrote it into the
program of the next section. The builder no longer writes it. They are byte copies of the
golden snapshots of that time.

They are kept for two purposes. The density-identity integration test evaluates them against
the dense reference. Another test undoes the ruled lines (the occasion-SD core and the
intercept centers) and requires the result to equal the stage-5 program byte for byte. Do not
edit or regenerate them.

# Gamma analyses 15/16: the program of the recorded fits

`cell_program.stan` and `cell_program__threaded.stan` are the program that analyses 15 and 16
compiled until 2026-12-25: the collapsed program, rewritten in cell coordinates with the
intercepts, slopes and level effects integrated out. The recovery fits recorded in
`documentation/gamma_dynamic_twofacet_validation.md` were made with it. The program that is
compiled now describes the same model in other coordinates
(`tests/fixtures/gamma_trt/README.md`).

They are kept so that the recorded fits can be tied to a program. Three integration test classes
evaluate them against the dense reference, and the simulation tools of analyses 15 and 16 name
their lines. Do not edit or regenerate them.

# Gamma analyses 15/16: the cell-coordinate prototype

`cell_prototype_g.stan` is the prototype of the cell-coordinate parameterization as it was
fitted on 2026-11-16, before any port into the builder (SHA-256
`bb9a1011da2783be75eb826f6183af5a128a790a0dd09ca2b5b9be38fca2ade7`). It is not production
code and is never emitted. It samples the same model as the stage-5 program under the
stage-5 prior (fixed intercept prior centers, half-t(3, 0, 0.35) on the occasion SDs) in
different coordinates: for every participant the person-by-occasion cell totals through a
per-person linear map, and the trial-side blocks through the symmetric partial
noncentering, with a start in which every SD is small and the whitened coordinates have
unit variance.

It is kept for one purpose. The dense reference (`PsyRATGammaDifftrtDensityReference`) has
a cell-coordinate mode that rebuilds the program's kept coordinates from the sampled ones.
The density-identity integration test requires that mode to reproduce the log density of
this file on three small designs and to detect six deliberately wrong variants of it. That
ties the reference to the program whose fits were compared with the archived ones, so that
`cell_program.stan` can be tested against the same reference. The reference cannot read the
program that is fitted now; that one has its own check (`tests/fixtures/gamma_trt/README.md`).
Do not edit or regenerate it. The comment in its header that names a local folder refers to
working notes that are not part of the repository.
