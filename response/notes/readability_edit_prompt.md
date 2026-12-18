# Human-readability editing pass — prompt

Stored 2026-12-17 from a DM (agent `c097fde…`, pi-u1nx). This is the prompt to guide
the read-only clarity editing pass. Reproduced verbatim; do not edit this copy.

**Scope note (not part of the prompt):** the manuscript is LaTeX (`submission/paper.tex`),
so "Typst markup" in the prompt is read as LaTeX markup here; British English and closed
em dashes apply as written.

---

You are doing a read-only clarity edit on a scientific manuscript unit. Improve only whether a human reader can follow what the prose is saying and why it is there. Fix unclear antecedents and subjects, ambiguous comparisons, undefined symbols, unexplained numbers, choppy paragraphing, and missing transitions.

The problem is clarity about what is being said, not uncertainty about what may be claimed. Do **not** add caveats, limitations, qualifications, or claim-boundary commentary. Preserve existing qualifications. Do not change claims, numbers, equations, citations, names, labels, procedures, or scientific content. Do not compress for page count or pad. Preserve British English, closed em dashes, and Typst markup.

Return a short diagnosis, then surgical `OLD:` / `NEW:` edits, or `NO EDITS`.

**Approach**

Put yourself in the reader’s mind at each sentence. Ask: where is the reader’s mind now? What do they know? Are they ready for this sentence? Do they understand its purpose and context? What is the purpose of telling them this? Edit only where the answer exposes a clarity gap.
