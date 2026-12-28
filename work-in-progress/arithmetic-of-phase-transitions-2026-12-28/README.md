# The Arithmetic of Phase Transitions — 28 December 2026

**Jason Gray and Nick Etz · Eidetic Arithmetic research draft**  
Assisted by OpenAI Astra; earlier authors and mathematical inputs retain their credits.

[PDF](Phase-Transitions.pdf) · [Complete source](Phase-Transitions.tex) · [Source identities](SOURCE-BLOBS.tsv) · [Checksums](SHA256SUMS)

This is the exact reading edition from Math b673abfb6d, including the historical title-page label “private research companion”, retained to preserve provenance; its publication here is as a dated research draft. It is a mathematical existence construction, not verified material-specific physics. The originating research record reports a build and source-level checks; run `make check` with the stated TeX environment. No new Lean or independent full proof replay is asserted.

- [Periodic markers, unselected ordering loci](periods.tex#L110): with finite nonnegative integer energies, finite range and analytic zero-field pressure, exactly the effective F-sigma sets on a rational compact positive inverse-temperature interval are positive-width loci of one odd sign over all invariant equilibrium states. Dimension bound 27 + 6×10¹⁴. The proof invokes the cited Douglas–Mghirbi independent-copy hierarchy, Durand–Romashchenko–Shen simulation, and other explicit primary results; the astronomical instruction table is not expanded or separately validated here.
- [Exact scalar half-widths](exact.tex): a nonnegative half-width with effectively closed hypograph and maximum strictly below one is realized in the same dimension regime; symmetry gives the whole interval of means.
- [Planar results](planar.tex): finite Boolean combinations of rational polynomial tests in the thermal bit probability are exact ordering loci. The scalar class is obtained as decreasing limits of planar models, not as one arbitrary planar realization.
- [Framework](framework.tex), [ground pressure](quadratic.tex), [fixed-positive-temperature bodies](thermal.tex), [selected scans](scan.tex), [unselected obstruction](ordinary.tex), [lower-dimensional reader](gate.tex) and [bibliography](bibliography.tex) are preserved alongside these later results.

No claim is made that hidden phases disappear where the reported sign is centered, that these are transitions of ordinary analytic pressure, or that this is an explicit simulation of a material. The eight-dimensional stationary forcing problem and single-model planar universality remain open. Literature priority has not been independently resolved.

Source commits include `c82e47feaf` (ordering locus), `b9a3aa55b5` (exact widths), and `daac1919cd` (planar results). Every source blob in this edition was exported without rewriting.
