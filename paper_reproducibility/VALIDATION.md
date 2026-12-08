# Validation record

The 10:49 manuscript v09 embeds the six retained PNG figure files listed in the
README byte for byte (SHA-256 comparison). On the recorded macOS/Python
platform, regenerating all six PNGs from the archived outputs produced the
same SHA-256 values. PDF metadata and renderings on other systems may differ.

The six original DNS input files were obtained locally and verified by
`fetch_dns.py` against the recorded hashes; they and their converted CSVs are
omitted from the release. The C kernel compiled with the command in the README.
The excluded-height relative error ranges obtained from the saved fits were
11.0411727091–22.4262918496% for wind-only and 7.2981847298–9.1004600877%
for wind plus one low-level stress. This is a same-profile consistency check,
not an independently held-out DNS case.

The included ELES.jl project and Julia/Zygote script were rerun at 400 layers.
Both the 3×7 Jacobian and the 63×6 finite-difference-check CSV arrays matched
the archived arrays exactly (maximum absolute difference 0). This verifies the
current snapshot's ability to reproduce these saved outputs, not the
unrecorded historical source hash. The source snapshot is from the project
named by the historical run script and predates the results.

Full new W/F and DNS ensembles, the entire set of optimizations, and
cross-platform reproduction were not rerun in this release check. W/F original
random seed metadata is incomplete as explained in the README.

A separate clean copy in `/private/tmp` was used to verify the listed local
DNS import, C compilation and all six plotting commands. The six generated
PNGs matched the files in the distribution, and hence those in the v09 Word
manuscript, byte for byte in this environment. The included Julia test suite
was also run directly with `--compiled-modules=existing`; all 153 assertions
in its 16 test groups passed. Julia package instantiation on a fresh machine
and operating systems other than this macOS setup were not tested.

The `fig7_ensemble/run.py` budget postprocessing was separately rerun in the
clean copy using the saved 10,000 wind-conditioned profiles and verified DNS
input. Its regenerated percentile arrays agreed with the archived arrays to a
maximum absolute difference of 1.31e-18. This is postprocessing of the saved
ensemble, not a new generation of 10,000 profiles.

A separate live download check also retrieved all six DNS source URLs and
verified their recorded SHA-256 values. This checks current availability and
identity; it does not establish a license for redistribution of derived data.
