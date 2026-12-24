# Spectral Faithfulness under Arithmetic Refinement

**Research draft — 23 December 2026.** Jason Gray.

[Manuscript (PDF)](Spectral-Faithfulness.pdf) · [LaTeX source](Spectral-Faithfulness.tex)

This manuscript studies spectral gaps for arithmetic holonomy walks, electric gauge Hamiltonians and mixed current products. The latest sections (52–54) give an argument for the exact all-frequency gap of the original nine-direction SU(3) walk at sufficiently small reciprocal steps, as well as a quantitative lower bound at arbitrary small rational steps. The gap has leading term (4t^2/7) on the reciprocal mesh. The denominator condition is substantive: uniformity over all sufficiently small real steps remains open. The compact group walk evolves in area; its gap is not a four-dimensional Yang–Mills physical mass gap.

This is an ongoing research manuscript, not a formally verified or independently refereed result. Sections 52–53 explicitly rely on the companion manuscript *Escape and Diffusion*, Sections 1–4, identified by a pinned source reference in the text; the [exact cited earlier source](../spectral-transfer/Escape-and-Diffusion-cited-source.tex) and [latest revised companion](../spectral-transfer/Escape-and-Diffusion.pdf) are now public in the [Spectral Transfer research package](../spectral-transfer/). The source citation in the original manuscript has an extra terminal character in the commit identifier; the archived blob resolves it. Earlier scope statements reflect earlier stages of the argument. The PDF and source are preserved byte-for-byte from the supplied edition, including its original credit and citations. No separate license or verification status is asserted for this draft.

## Independent proof audit

[Audit PDF](AUDIT-Spectral-Faithfulness.pdf) · [Audit TeX](AUDIT-Spectral-Faithfulness.tex), December 23, 2026. The independent AI-assisted review of §§52–54 and the underlying product comparisons found no fatal gap. It derives the sharper expansion $4/(7N^2)-9/(28N^4)+O(N^{-6})$, dimension 18 of the minimizing Haar eigenspace, and next rescaled spectral minimum $9/7$. The review is not peer review or formal verification; arbitrary real spacings remain open.

Source Git blob IDs: PDF `6e4dcc00936b2face075e0ec49cf7b079bbc5a4f`; TeX `3d8dc9ec7075a67e58da996154ca43eeba067ecb`.

## Further research on arbitrary real spacing

[Persistent Angular Collisions and the Real Spacing Problem](../persistent-collisions/) collects the continuation through §39 together with the extended audit through §34 and its exact cited earlier source. The all-real spacing problem remains open; the reciprocal-mesh manuscripts and original audit above are unchanged.
