"""Audit group contact_methods: software and settings of the human contact maps (Methods, "Hi-C, Pore-C and CiFi pipeline") and the sidedness of the tests (Statistics). The numbers of the contact analysis are in contact3d.py. Sources: data/audit_sources/contact_methods/
(made by scripts/ci/audit_groups/make_contact_methods_sources.sh) and the scripts that ran the tests."""
import itertools, math, re
import numpy as np
from decimal import Decimal, ROUND_HALF_UP
from scipy.stats import rankdata, spearmanr

G = "contact_methods"
D = "data/audit_sources/contact_methods/"
SC = D + "numbers_files/similarity_contact_sources/"
SN = D + "numbers_files/sim_hic_null/"
LOG = SC + "sim_log_lines.tsv"
SIMRUN = "scripts/hic/simrerun/run_simchain.sh"
hap = lambda s: re.sub(r"_(MATERNAL|PATERNAL)", "", s)  # chr10_PATERNAL_q -> chr10_q
mb = lambda bp, d=2: str((Decimal(bp) / Decimal(10 ** 6)).quantize(Decimal(1).scaleb(-d), ROUND_HALF_UP))  # megabases, decimal rounding half up


def run(A):
    P, L, E = A.PAPER, A.LETTER, A.EXEMPT
    CONV, NAME = E[4], E[3]
    pc = lambda v, d=1: f"{100 * v:.{d}f}%"
    pf = lambda p: A.sci(p) if p < 1e-3 else f"{p:.2f}"  # p value of a permutation test as the text writes it
    g = A.grab

    # ---- software, from the environment listing, the logs of the final runs and the HiC-Pro files of the paper's Hi-C run
    tools = SC + "rerun_cifi.log.filtered"
    meta = D + "hicpro/porec_1.0-rebuilt.conda_meta.txt"
    env = lambda pkg: g(meta, rf"^{pkg}-(\d+(?:\.\d+)*)-")
    logv = lambda pkg: g(tools, rf"^\[20[^\]]*\] tools: (?:[^;]*; )*?{pkg} (\d+(?:\.\d+)*)")  # tools line of the CiFi rerun (pore-c-py, minimap2, pairtools, samtools, cooler)
    pcp, mm, pt, sa, co = (logv(x) for x in ("pore-c-py", "minimap2", "pairtools", "samtools", "cooler"))
    for pkg, v in (("pore-c-py", pcp), ("minimap2", mm), ("pairtools", pt), ("samtools", sa), ("cooler", co)):
        A.fact(G, f"{pkg} of the CiFi rerun log equals the version in the rebuilt paper environment", env(pkg) == v, meta + " + " + tools)
    verfile = D + "logs/upstream_HG002_50000.2955197.versions.txt"
    py, co2, npv, spv, pdv, skl = g(verfile, r"; (\d+\.\d+\.\d+ \d+\.\d+\.\d+ \d+\.\d+\.\d+ \d+\.\d+\.\d+ \d+\.\d+\.\d+ \d+\.\d+\.\d+); script md5").split()
    for pkg, v in (("python", py), ("cooler", co2), ("numpy", npv), ("scipy", spv), ("pandas", pdv)):
        A.fact(G, f"{pkg} of the final contact_stats run equals the version in the rebuilt paper environment", env(pkg) == v, meta + " + " + verfile)
    hp = {x: g(D + f"hicpro/{x}/hicpro_output/logs/001/build_raw_maps.log", r"/HiC-Pro_(\d+\.\d+\.\d+)/scripts/build_matrix") for x in ("HG002", "CHM13")}
    A.fact(G, "the Hi-C runs of HG002 and CHM13 used the same HiC-Pro", len(set(hp.values())) == 1, D + "hicpro/*/hicpro_output/logs/001/build_raw_maps.log")
    envs = {x: g(D + f"hicpro/{x}/hicpro_output/logs/001/mapping_step1.log", r"/usr/local/anaconda/envs/(HiC-Pro_v[\d.]+)/bin/bowtie2 ") for x in ("HG002", "CHM13")}
    image = D + "hicpro/hicpro_image_conda_meta.txt"; binv = D + "hicpro/hicpro_image_bowtie2_version.txt"
    bt = g(binv, r"/HiC-Pro_v\d+\.\d+\.\d+/bin/bowtie2-align-s version (\d+(?:\.\d+)*)$")  # the Bowtie2 binary of the HiC-Pro image, which mapped the Hi-C reads
    A.fact(G, "the version printed by that binary equals the bowtie2 package of the image listing", bt == g(image, r"^bowtie2-(\d+(?:\.\d+)*)-"), binv + " + " + image)
    A.fact(G, "HiC-Pro mapped the Hi-C reads with the Bowtie2 of its own conda environment (same environment name as the image listing)", set(envs.values()) == {"HiC-Pro_v" + hp["HG002"]}, D + "hicpro/*/hicpro_output/logs/001/mapping_step1.log + " + image)
    hp = hp["HG002"]
    S1 = "scripts-and-logs: " + meta + ", " + tools + ", " + verfile
    A.log(f"versions: pore-c-py {pcp}, minimap2 {mm}, pairtools {pt}, samtools {sa}, cooler {co}, python {py}, numpy {npv}, pandas {pdv}, scipy {spv}, HiC-Pro {hp}, Bowtie2 of the HiC-Pro image {bt}")
    A.need(G, P, f"with pore-c-py {pcp}, minimap2 {mm} and pairtools {pt}, and Hi-C with HiC-Pro {hp}", S1 + ", " + D + "hicpro/HG002/hicpro_output/logs/001/build_raw_maps.log")
    A.need(G, P, f"and Bowtie2 {bt}, binning contacts", binv + " (bowtie2-align-s of the HiC-Pro image, the binary named in mapping_step1.log)")
    A.need(G, P, f"binning contacts with cooler {co} and samtools {sa} under Python {py} (numpy {npv}, pandas {pdv}, scipy {spv})", S1)

    # ---- HiC-Pro and pairtools settings, bin sizes, balancing
    cfg = lambda x, k: g(D + f"hicpro/{x}/config-hicpro.txt", rf"^{k} = (\d+)\s*$", int)
    mq, rm = cfg("HG002", "MIN_MAPQ"), cfg("HG002", "RM_MULTI")
    A.fact(G, "HG002 and CHM13 HiC-Pro configurations have the same MIN_MAPQ and RM_MULTI", (mq, rm) == (cfg("CHM13", "MIN_MAPQ"), cfg("CHM13", "RM_MULTI")), D + "hicpro/*/config-hicpro.txt")
    A.fact(G, "Bowtie2 ran in local mode (--local in BOWTIE2_GLOBAL_OPTIONS) in both HiC-Pro configurations", all(g(D + f"hicpro/{x}/config-hicpro.txt", r"^BOWTIE2_GLOBAL_OPTIONS = .*(--local) ") == "--local" for x in ("HG002", "CHM13")), D + "hicpro/*/config-hicpro.txt")
    A.need(G, P, f"(HiC-Pro \\textttMIN\\_MAPQ {mq}, \\textttRM\\_MULTI {rm}, Bowtie2 local mode)", D + "hicpro/HG002/config-hicpro.txt")
    pr = "scripts/hic/porec_mapq_rerun.sbatch"; mq1 = g(pr, r"parse2 default --min-mapq (\d+)\)", int); mq0 = g(pr, r'MQS="\d+ (\d+)"', int)
    cmp_ = SC + "rerun_cifi.compare.txt"; cmpp = SN + "rerun_porec.compare.txt"
    A.fact(G, "the CiFi and Pore-C reruns with the parse2 default (--min-mapq 1) reproduce the paper's matrices pixel by pixel", g(cmp_, r"differing pixels (\d+);", int) == 0 == g(cmpp, r"differing pixels (\d+);", int), cmp_ + " + " + cmpp)
    A.need(G, P, f"(its default \\texttt-min-mapq {mq1}), and we also rebuilt both with multi-mapping monomers kept (\\texttt-min-mapq {mq0})", pr)
    attrs = A.tsv(D + "hicpro/mcool_balance_attrs.tsv"); res = sorted({int(r["resolution_bp"]) for r in attrs})
    cfgres = sorted(int(x) // 1000 for x in g(D + "hicpro/HG002/config-hicpro.txt", r"^BIN_SIZE = ([\d ]+)$").split())
    A.fact(G, "the resolutions of the four mcool files equal the BIN_SIZE list of the HiC-Pro configuration", [x // 1000 for x in res] == cfgres, D + "hicpro/mcool_balance_attrs.tsv + config-hicpro.txt")
    ig = {int(r["ignore_diags"]) for r in attrs}; A.fact(G, "all four matrices at all resolutions were balanced with one ignore_diags value", len(ig) == 1, D + "hicpro/mcool_balance_attrs.tsv"); ig = ig.pop()
    A.fact(G, "all four matrices were balanced genome-wide (cis_only False)", {r["cis_only"] for r in attrs} == {"False"}, D + "hicpro/mcool_balance_attrs.tsv")
    A.fact(G, "the cooler help says that ignore_diags 2 ignores the diagonals -1, 0, 1 (the main diagonal and one on each side)", g(D + "hicpro/cooler_balance_help.txt", rf"{ig} ignores diagonals \((-1, 0, 1)\)") == "-1, 0, 1", D + "hicpro/cooler_balance_help.txt")
    A.need(G, P, f"ignoring the main diagonal and the {A.WORD[2 * (ig - 1)]} next to it (\\texttt-ignore-diags {ig})", D + "hicpro/mcool_balance_attrs.tsv + " + D + "hicpro/cooler_balance_help.txt")

    # ---- Statistics and reproducibility paragraph: sidedness and P value formula as written in each script
    for what, f_, rx in (("end profiles: one-sided circular shifts, 1 + count", "scripts/ci/end_profile_crosscorr.py", r"\(1 \+ sum\(v is not None and v >= r for v in null\)\) / n"),
                         ("module order and repertoire: two-sided around the permutation mean, arms permuted, 1 + count", "scripts/cladistics/arm_module_arm_permutation.py", r"p2 = \(1 \+ \(abs\(T\[:, q\] - m\[q\]\) >= abs\(o\[q\] - m\[q\]\) - e\)\.sum\(\)\) / \(N \+ 1\)"),
                         ("arm types: count over permutations", "scripts/cladistics/peerq3_arm_type_asymmetry.py", r"pPQ = sum\(1 for g in gperm if g\[2\] <= tot\[3\]\) / n"),
                         ("tip genes: two-sided", "scripts/ci/telomere_profile_arms.py", r'mannwhitneyu\(x, y, alternative="two-sided"\)'),
                         ("Fisher: simulated tables", "scripts/popgen/fst_from_affinity.py", r"fisher\.test\(m, simulate\.p\.value = TRUE")):
        A.fact(G, f"P value rule in the code, {what}", re.search(rx, (A.ROOT / f_).read_text()) is not None, f_)
    for ph_ in ("The Fisher exact tests on 2×5 tables have no direction", "Permutation p values that we computed are (1 + the number of permutations at least as extreme as the observed value) / (1 + the number of permutations)"): A.exempt(P, ph_, A.EXEMPT[4])
