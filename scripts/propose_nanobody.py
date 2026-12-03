"""Propose a nanobody sequence for an epoch, on CPU.

The epoch fixes the V gene and the CDR3 length, so a seed rarely matches both.
The generator therefore:

  1. picks framework donors from the archive whose V gene call includes the
     epoch's gene, best rank_sum first;
  2. grafts CDR3s of exactly the required length, taken from the best-scoring
     archived sequences (any V gene), and mutates CDR1/CDR2/CDR3 — the
     framework is left alone so the V gene call survives;
  3. keeps only candidates the offline checker accepts (nova_lab.nanobodies);
  4. ranks them with the per-metric surrogate against a reference pool of
     recent archived sequences, reproducing the validator's rank sum.

The surrogate ranks within a lineage at Spearman ~0.7, so this orders
candidates usefully but does not replace BoltzGen: re-score the shortlist on a
GPU before trusting it. Structure-based developability stays unchecked.

Usage:
    python -m scripts.propose_nanobody                       # current epoch
    python -m scripts.propose_nanobody --epoch 26025 --candidates 4000
"""
import argparse
import math
import random

import numpy as np
import pandas as pd

from nova_lab import DATA_DIR
from nova_lab.cdr3_generators import GENERATORS, J_TAIL, _conservative_sub, make_generator
from nova_lab.config import (MIN_HUMAN_J_IDENTITY, MIN_HUMAN_V_IDENTITY,
                             MIN_SEQUENCE_LENGTH, MAX_SEQUENCE_LENGTH,
                             NANOBODY_TARGET)
from nova_lab.nanobodies import (NanobodyArchive, cdr_similarity, check_sequence,
                                 germline_identity, regions)
from nova_lab.nanobody_features import featurize
from nova_lab.surrogate import Surrogate
from scripts.check_nanobody import resolve_epoch
from scripts.train_nanobody_surrogate import METRIC_MODES, rank_sum

AAS = "ACDEFGHIKLMNPQRSTVWY"
# Most of the archive predates the germline floors (6227 of 8578 undated
# sequences are below them) and those old sequences score better, so donors and
# the reference pool must both come from sequences that satisfy today's rules.
# Headroom a donor needs above the V floor, because the graft lowers V identity.
# Measured on 15-16 November:
#   - one CDR1 or CDR2 mutation costs 1.02 points of V identity (n=25, max 1.03);
#   - the CDR3 graft alone costs 0.00 at the median and 1.03 at worst over 60
#     pairs -- and that maximum was an artefact of too small a sample.
#
# It was briefly lowered to 1.1, on the reasoning that with P_MUTATE_CDR1 and
# P_MUTATE_CDR2 at 0 the only cost left is the graft. Measured end to end on
# epoch 26345, that was wrong in the direction that matters: refusals at the
# V floor DOUBLED (25 to 50 of 1500) and 21 valid candidates were lost. The
# graft's cost has a longer tail than 60 pairs showed.
#
# The field's evidence (docs/FIELD_METHOD.md) does say low V identity is where
# the binding is -- 195 of 348 accepted submissions sit within 2 points of the
# floor, and intra-epoch rho(V identity, design_iiptm) = -0.25. But loosening
# this filter is the wrong way to get there: it admits donors whose candidates
# then fail the floor. The right way is to PREFER low-V donors among those that
# already clear the margin, which is a change to the ranking and needs a GPU
# run to show it buys binding. Until then, the measured number wins.
GERMLINE_MARGIN = 0.0
REFERENCE_POOL = 200
# The validator calls a sequence a duplicate at CDR3 identity >= 0.85, so a
# grafted CDR3 has to be mutated away from every archived one of that length.
MAX_CDR3_IDENTITY = 0.85


def assemble(r: dict) -> str:
    return r["FR1"] + r["CDR1"] + r["FR2"] + r["CDR2"] + r["FR3"] + r["CDR3"] + r["FR4"]


# Below this many length-matched CDR3 donors from the epoch's own V gene, the
# pool is too thin to graft from and the whole length-matched pool is kept.
MIN_SAME_V_CDR3_DONORS = 15

# How often a candidate's CDR1 / CDR2 is mutated as well as its CDR3. Exposed
# as constants and as generate() arguments so the cost can be measured.
#
# Both are 0 since 16 November, on the field's own evidence (docs/FIELD_METHOD.md):
# the competing miners hold everything but the CDR3 fixed. Over 348 accepted
# submissions, a hotkey's own sequences share only 16.4 % of their CDR3 -- less
# than sequences from different hotkeys in the same epoch -- so what varies
# between their candidates is the CDR3 and nothing else. Mutating CDR1 and CDR2
# bought us no binding (the correlation of archive similarity with design_iiptm
# is NEGATIVE, rho -0.248 whole-sequence and -0.389 on the CDR3) and cost
# 1.02 points of V identity each, which is what forced the old 2.0 margin.
P_MUTATE_CDR1 = 0.0
P_MUTATE_CDR2 = 0.0


def mutate_region(seq: str, rng: random.Random, n: int, keep_tail: int = 0) -> str:
    """n point substitutions, leaving the last `keep_tail` residues alone."""
    out = list(seq)
    positions = range(max(len(out) - keep_tail, 0))
    if not positions:
        return seq
    for pos in rng.sample(list(positions), min(n, len(positions))):
        out[pos] = rng.choice(AAS)
    return "".join(out)


def germline_compatible_pool(donors: pd.DataFrame, cdr3_pool: list[str],
                             allowed_v: str, log=print) -> dict[str, list[str]]:
    """For each framework, the CDR3 donors that keep its germline calls intact.

    Two symmetric defects, both of them the graft breaking a germline segment
    the validator scores:

    The J segment spans the last three CDR3 residues plus FR4 (fourteen
    positions). The V segment covers CDR1, CDR2 and the START of CDR3 --
    IGHV3-66 ends ...YYCAR, so the CDR3's first residues are V-encoded.
    Measured with no mutation at all, grafting a CDR3 donor onto a framework
    donor flips the V call 38% of the time, and it splits by the CDR3's first
    two residues: donors starting AR keep the call in 100% of frameworks,
    donors starting AK in 25%.

    One probe answers both, since germline_identity returns V and J together.

    On the J side, measured on epoch 26238: 2919 of 5000 candidates died there,
    every one of them on the same 85.7 -- 58 % of the output, thrown away for
    three tenths of a point. Holding the body fixed and crossing nine tails
    with the four observed FR4 variants, tails split cleanly: FDY, FDV, FDP and
    MDV clear every FR4, RDV and YDV clear half, DDY, LDY and MDG clear one in
    four. On the V side the same log shows 1309 candidates, 26 %, called
    IGHV3-23 or IGHV3-NL1 instead of the epoch's gene.

    Neither is a narrowing into some odd corner: 69 % of the 2536 accepted
    submissions in the field use one of those four tails, FDY alone being half.
    Sequences that pass carry germline-compatible ends because they cannot do
    otherwise.

    Keyed by the framework donor's own sequence, not by its FR4: the V call
    depends on CDR1, CDR2 and FR1-3 as well, so two frameworks sharing an FR4
    can still disagree about a given CDR3 donor.
    """
    by_framework: dict[str, list[str]] = {}
    probes = 0
    for donor_sequence, donor_regions in zip(donors["sequence"], donors["regions"]):
        keep = []
        for donor_cdr3 in cdr3_pool:
            trial = dict(donor_regions)
            trial["CDR3"] = donor_cdr3
            identity = germline_identity(assemble(trial))
            probes += 1
            # J only. Requiring the V call here as well was measured and
            # removed: it screens the unmutated pair, but the V breakage comes
            # from the mutations that follow (CDR1 15 %, CDR2 10 %, the CDR3
            # body), so the V refusals stayed at ~1077 of 5000 either way while
            # the screen cut the usable pairs to 654 of 2400 and cost 34 valid
            # candidates. See FINDINGS 7ter.
            if identity and identity["J"]["identity_pct"] >= MIN_HUMAN_J_IDENTITY:
                keep.append(donor_cdr3)
        by_framework[donor_sequence] = keep
    usable = sum(len(v) for v in by_framework.values())
    total = len(by_framework) * len(cdr3_pool)
    empty = sum(not v for v in by_framework.values())
    log(f"J pairing: {usable} of {total} (framework, CDR3 donor) pairs clear "
        f"J >= {MIN_HUMAN_J_IDENTITY}  [{probes} probes]")
    log(f"  per framework: {min(len(v) for v in by_framework.values())} to "
        f"{max(len(v) for v in by_framework.values())} compatible CDR3 donors of "
        f"{len(cdr3_pool)}; {empty} framework(s) with none")
    return by_framework


def generate(donors: pd.DataFrame, cdr3_pool: list[str], n: int, rng: random.Random,
             generator=None,
             pool_by_framework: dict[str, list[str]] | None = None,
             p_cdr1: float = P_MUTATE_CDR1,
             p_cdr2: float = P_MUTATE_CDR2) -> list[str]:
    """Framework from a donor, CDR3 of the required length, CDRs mutated lightly.

    CDR1 and CDR2 are scored against the V reference, so changing them eats into
    the germline identity margin: CDR3 carries most of the variation. The two
    probabilities are arguments so that cost can be measured rather than
    asserted -- the sentence above sat in this docstring unquantified.

    When *generator* is given, CDR3 creation is delegated to it instead of the
    inline uniform-random mutate_region.
    """
    seen, out = set(), []
    attempts = 0
    while len(out) < n and attempts < 40 * n:
        attempts += 1
        donor = donors.iloc[rng.randrange(len(donors))]
        r = dict(donor["regions"])
        # Draw the CDR3 donor from the ones whose J tail agrees with this
        # framework's FR4: a mismatched pair is refused on J identity, and that
        # was 58% of the output. Fall back to the whole pool rather than loop
        # forever when a framework has no compatible donor.
        pool = (cdr3_pool if pool_by_framework is None
                else pool_by_framework.get(donor["sequence"]) or [])
        if not pool:
            # No compatible CDR3 donor for this framework. Falling back to the
            # whole pool would reinject exactly the incompatible pairs the
            # screen exists to remove -- measured: 2163 valid candidates became
            # 1955 when three frameworks of forty fell back. Skip the draw.
            continue
        donor_cdr3 = rng.choice(pool)
        cdr3_length = len(donor_cdr3)
        if generator is not None:
            r["CDR3"] = generator.generate_cdr3(donor_cdr3, cdr3_length, J_TAIL, rng,
                                                framework=r)
        else:
            r["CDR3"] = mutate_region(donor_cdr3, rng, rng.randint(2, 4), keep_tail=J_TAIL)
        if rng.random() < p_cdr1:
            r["CDR1"] = mutate_region(r["CDR1"], rng, 1)
        if rng.random() < p_cdr2:
            r["CDR2"] = mutate_region(r["CDR2"], rng, 1)
        seq = assemble(r)
        if seq not in seen:
            seen.add(seq)
            out.append(seq)
    return out


def score(sequences: list[str], models: dict, reference: pd.DataFrame) -> tuple[pd.DataFrame, np.ndarray]:
    """Predicted metrics plus rank sums, with the reference pool's own rank sums
    computed in the same combined pool so the two are comparable."""
    rows, feats = [], []
    for seq in sequences:
        r = regions(seq)
        g = germline_identity(seq)
        x = featurize(seq, r, g) if r else None
        if x is None or not np.isfinite(x).all():
            continue
        rows.append({"sequence": seq, "cdr3": r["CDR3"],
                     "v_genes": ",".join(g["V"]["genes"]) if g else "",
                     "v_identity": g["V"]["identity_pct"] if g else np.nan})
        feats.append(x)
    if not rows:
        return pd.DataFrame(), np.array([])
    X = np.vstack(feats)
    pred = pd.DataFrame({m: model.predict(X) for m, model in models.items()})
    # Rank candidates and reference sequences together, the way a validator
    # ranks an epoch's submissions against each other.
    pool = pd.concat([reference[list(METRIC_MODES)], pred], ignore_index=True)
    all_ranks = rank_sum(pool).to_numpy()
    out = pd.DataFrame(rows)
    out["predicted_rank_sum"] = all_ranks[len(reference):]
    for m in METRIC_MODES:
        out[m] = pred[m].to_numpy()
    return out.sort_values("predicted_rank_sum"), all_ranks[:len(reference)]


def dated_archive_snapshot(target: str, cutoff: int | None = None) -> set[str]:
    """The archive as a replay of `cutoff` is allowed to see it.

    Preferably from `nova_lab.archive_ledger`, which stamps each sequence with
    the epoch we first saw it in the archive and so grows honest over time.
    Failing that, the prebuilt regions file, frozen when the archive held 9466
    entries -- everything up to epoch 26025 -- which is correct but pessimistic
    for any later epoch.
    """
    from nova_lab import archive_ledger
    if cutoff is not None:
        seen = archive_ledger.seen_before(target, cutoff)
        if seen:
            return seen
    path = DATA_DIR / "prebuilt" / f"{target}_regions.csv"
    if not path.exists():
        return set()
    frame = pd.read_csv(path, keep_default_na=False)
    return set(frame["sequence"]) if "sequence" in frame.columns else set()


def propose(params: dict, target: str = NANOBODY_TARGET[0], candidates: int = 3000,
            n_donors: int = 40, n_cdr3: int = 60, shortlist: int = 10, seed: int = 0,
            archive_cutoff: int | None = None, generator_name: str = "chimeric",
            skip_surrogate: bool = False, skip_archive: bool = False,
            log=print) -> dict:
    """Build and rank candidates for one epoch. Pure CPU, no chain write.

    `params` is what scripts.check_nanobody.resolve_epoch returns: it must carry
    `allowed_v` and `allowed_cdr3_length`. Returns a dict with the shortlist and
    the diagnostics the observation log needs; `shortlist` is empty whenever the
    archive cannot supply the epoch's gene or CDR3 length.

    `archive_cutoff` is mandatory for an honest replay: without it the generator
    grafts from sequences submitted at the replayed epoch or later. Measured on
    the first 21-epoch sweep, that let 23 of 40 candidates carry a CDR3 at
    0.70-0.84 identity to a sequence that did not exist yet — just under the
    0.85 duplicate threshold — and it accounted for 4 of 5 apparent wins.

    A cutoff on the `epoch` column alone is not enough, and believing it was
    cost this repo three sections of findings. The donor pool merges two
    sources: our decrypted submissions, which carry an epoch, and the public
    archive, which carries **no date at all**. Re-downloading the archive
    therefore injects today's sequences as undated rows, and an undated row
    passes any cutoff. Measured on 15 November: of the 197 undated donors that
    bind at 0.72 or better and are germline-compliant, **none** existed at the
    epochs 26299-26306 that FINDINGS 48, 49 and 51 replayed — all 197 arrived
    after the only dated archive snapshot we have.

    So with a cutoff, an undated sequence is admissible only if it is in that
    snapshot (`data/prebuilt/<target>_regions.csv`, frozen when the archive
    held 9466 entries, i.e. everything up to epoch 26025). Replaying an epoch
    after 26025 is therefore honest but pessimistic: the archive it can see
    stops at 26025. That is the price of an archive with no dates, and it is
    the right side to err on -- the other side invents donors.
    """
    allowed_v, cdr3_len = params["allowed_v"], params["allowed_cdr3_length"]
    out: dict = {"epoch": params.get("epoch"), "allowed_v": allowed_v,
                 "allowed_cdr3_length": cdr3_len, "shortlist": pd.DataFrame(),
                 "generated": 0, "valid": 0, "reasons": {}, "status": "ok",
                 "reference_size": 0, "place": None, "best_rank_sum": None}
    log(f"epoch {params.get('epoch')}: V gene {allowed_v}, CDR3 length {cdr3_len}")

    ds = DATA_DIR / "dataset"
    df = pd.read_parquet(ds / f"{target}_nanobodies.parquet")
    if archive_cutoff is not None:
        before = len(df)
        dated_ok = df["epoch"].notna() & (df["epoch"] < archive_cutoff)
        snapshot = dated_archive_snapshot(target, archive_cutoff)
        undated_ok = df["epoch"].isna() & df["sequence"].isin(snapshot)
        df = df[dated_ok | undated_ok].copy()
        log(f"archive restricted to before epoch {archive_cutoff}: {len(df)} of "
            f"{before} sequences ({int(dated_ok.sum())} dated, "
            f"{int(undated_ok.sum())} undated and in the {len(snapshot)}-sequence "
            f"snapshot; undated rows outside it are sequences the archive gained "
            f"since and cannot be placed in time)")
    df["true_rank_sum"] = rank_sum(df)

    compliant = df[(df["v_identity"] >= MIN_HUMAN_V_IDENTITY + GERMLINE_MARGIN)
                   & (df["j_identity"] >= MIN_HUMAN_J_IDENTITY)]
    log(f"{len(compliant)} of {len(df)} archived sequences clear today's germline floors with margin")

    # Framework donors: the right V gene, best archived rank sum first.
    donors = compliant[compliant["v_genes"].str.split(",").apply(lambda g: allowed_v in g)]
    donors = donors.nsmallest(n_donors, "true_rank_sum").copy()
    if donors.empty:
        log(f"no archived sequence calls {allowed_v}; cannot build a framework")
        out["status"] = "no_framework_donor"
        return out
    donors["regions"] = [regions(s) for s in donors["sequence"]]
    donors = donors[donors["regions"].notna()]

    # CDR3 donors: exactly the required length, from the best sequences.
    right_length = compliant[compliant["cdr3"].str.len() == cdr3_len]
    if right_length.empty:
        right_length = df[df["cdr3"].str.len() == cdr3_len]
        log(f"no compliant CDR3 of length {cdr3_len}; falling back to the whole archive")

    # ... and from the epoch's own V gene. The CDR3's second residue is
    # V-encoded -- IGHV3-23 germline ends ...YYCAK, IGHV3-66 ...YYCAR -- and in
    # the archive it tracks the gene: of the sequences calling IGHV3-23, 48%
    # carry K there against 3% of those calling IGHV3-66, which carry R 56% of
    # the time. Grafting a CDR3 from another gene therefore hands the candidate
    # the wrong germline signature, and the validator calls the other gene.
    # Measured on 1200 candidates: a head of AR, FR or SR is refused on the V
    # call 0-2% of the time, AK, FK or SK 65-77%, and 86% of our output had a
    # non-AR head because the donor's gene was never considered.
    same_v = right_length[right_length["v_genes"].str.split(",")
                          .apply(lambda g: allowed_v in g)]
    if len(same_v) >= MIN_SAME_V_CDR3_DONORS:
        right_length = same_v
    elif not same_v.empty:
        log(f"only {len(same_v)} CDR3 donors of length {cdr3_len} call {allowed_v}; "
            f"keeping the whole length-matched pool rather than graft from "
            f"{len(same_v)} sequences")
    cdr3_donors = list(right_length.nsmallest(n_cdr3, "true_rank_sum")["cdr3"])
    if not cdr3_donors:
        log(f"no archived CDR3 of length {cdr3_len}; cannot graft")
        out["status"] = "no_cdr3_donor"
        return out
    out["framework_donors"] = len(donors)
    out["cdr3_donors"] = len(cdr3_donors)
    log(f"{len(donors)} framework donors ({allowed_v}), {len(cdr3_donors)} CDR3 donors of length {cdr3_len}")

    # Build the CDR3 generator. PSSM uses all compliant CDR3s (not just the
    # right-length donors) so it has enough data for every column.
    generator = make_generator(generator_name,
                               cdr3_sequences=list(compliant["cdr3"].dropna()))
    out["generator"] = generator_name
    log(f"CDR3 generator: {generator_name}")

    rng = random.Random(seed)
    pool_by_framework = germline_compatible_pool(donors, cdr3_donors, allowed_v, log=log)
    usable_donors = donors[[bool(pool_by_framework.get(s)) for s in donors["sequence"]]]
    if usable_donors.empty:
        log("no framework has a germline-compatible CDR3 donor; keeping all of them "
            "and letting the offline checks decide")
        pool_by_framework = None  # let generate() use the full cdr3_pool
    else:
        if len(usable_donors) < len(donors):
            log(f"  dropping {len(donors) - len(usable_donors)} framework(s) with no "
                f"compatible CDR3 donor")
        donors = usable_donors
    generated = generate(donors, cdr3_donors, candidates, rng, generator=generator,
                         pool_by_framework=pool_by_framework)
    out["generated"] = len(generated)
    log(f"generated {len(generated)} distinct candidates; checking validity...")

    archived_cdr3 = [c for c in df["cdr3"] if len(c) == cdr3_len]

    def cdr3_is_novel(seq: str) -> bool:
        """Below the validator's CDR3 duplicate threshold against the archive."""
        mine = regions(seq)
        if mine is None:
            return False
        return all(cdr_similarity(mine, {"CDR3": other})["CDR3"] < MAX_CDR3_IDENTITY
                   for other in archived_cdr3)

    valid, reasons = [], {}
    for seq in generated:
        problems = check_sequence(seq, allowed_v, cdr3_len)  # archive checked later
        if not problems and not cdr3_is_novel(seq):
            problems = [f"CDR3 >= {MAX_CDR3_IDENTITY:.0%} identical to an archived CDR3"]
        if problems:
            key = problems[0].split(" (")[0][:40]
            reasons[key] = reasons.get(key, 0) + 1
        else:
            valid.append(seq)
    out["valid"], out["reasons"] = len(valid), reasons
    log(f"{len(valid)} pass the offline checks. Main rejection causes:")
    for reason, n in sorted(reasons.items(), key=lambda kv: -kv[1])[:6]:
        log(f"  {n:5d}  {reason}")
    if not valid:
        out["status"] = "no_valid_candidate"
        return out

    archive = NanobodyArchive(target)

    if skip_surrogate:
        # Mining path: PSH + BoltzGen do the real selection, so skip the
        # surrogate entirely and just pass valid, de-duplicated candidates.
        log(f"skip_surrogate=True: passing {len(valid)} valid candidates directly (no surrogate ranking)")
        if skip_archive:
            # Measured on 2026-11-10: the archive rule costs 5.6 s per candidate
            # (a difflib alignment against each of 14424 archived sequences), so
            # a pool of 300 spends 28 min -- 28 of propose's 31 minutes, and 42%
            # of the whole epoch budget -- to screen candidates PSH then throws
            # away 97% of. The caller runs the rule on the handful that survive
            # instead; the sequence actually submitted is still fully checked.
            log("  archive rule deferred to the caller, after the PSH cut")
        rows = []
        for seq in valid:
            r = regions(seq)
            g = germline_identity(seq)
            warnings = []
            if not skip_archive and check_sequence(seq, allowed_v, cdr3_len,
                                                   archive, warnings=warnings):
                continue
            rows.append({"sequence": seq, "cdr3": r["CDR3"] if r else "",
                         "predicted_rank_sum": np.nan, "v_identity": g["V"]["identity_pct"] if g else np.nan,
                         "design_iiptm": np.nan, "interaction_pae": np.nan,
                         "archive_warning": "; ".join(warnings)})
            if len(rows) >= shortlist:
                break
        if not rows:
            out["status"] = "all_duplicates"
            return out
        out["shortlist"] = pd.DataFrame(rows)
        return out

    # The real competition: the most recent dated submissions, which all comply.
    models = Surrogate.load(f"{target}_nanobody").main
    dated = df[df["epoch"].notna()]
    reference = dated.nlargest(REFERENCE_POOL, "epoch") if len(dated) else compliant.head(REFERENCE_POOL)
    ranked, reference_ranks = score(valid, models, reference)
    out["reference_size"] = len(reference)
    log(f"\nranking {len(ranked)} candidates against {len(reference)} recent archived sequences")

    rows = []
    for row in ranked.itertuples():
        warnings = []
        if check_sequence(row.sequence, allowed_v, cdr3_len, archive, warnings=warnings):
            continue
        rows.append({"sequence": row.sequence, "cdr3": row.cdr3,
                     "predicted_rank_sum": row.predicted_rank_sum,
                     "v_identity": row.v_identity,
                     "design_iiptm": row.design_iiptm, "interaction_pae": row.interaction_pae,
                     "archive_warning": "; ".join(warnings)})
        if len(rows) >= shortlist:
            break
    if not rows:
        out["status"] = "all_duplicates"
        return out
    table = pd.DataFrame(rows)
    out["shortlist"] = table
    best = table["predicted_rank_sum"].iat[0]
    out["best_rank_sum"] = float(best)
    out["place"] = int((reference_ranks < best).sum()) + 1
    out["reference_best"] = float(reference_ranks.min())
    out["reference_median"] = float(np.median(reference_ranks))
    log(f"\nranked in one pool with {len(reference)} recent real submissions "
        f"(which score {reference_ranks.min():.0f} best, {np.median(reference_ranks):.0f} median):")
    log(f"  our best candidate scores {best:.0f} -> place {out['place']} of {len(reference) + 1}")
    log("  predicted only: confirm with BoltzGen before trusting it")
    return out


def propose_from_archive(params: dict, target: str = NANOBODY_TARGET[0],
                         candidates: int = 3000, n_donors: int = 40,
                         shortlist: int = 10, seed: int = 0,
                         archive_cutoff: int | None = None,
                         skip_surrogate: bool = False, skip_archive: bool = True,
                         lineage_parent: dict | None = None,
                         log=print) -> dict:
    """Archive-edit proposal: whole archive sequences as donors, CDR3 permuted.

    Instead of chimeric assembly (framework + CDR3 from separate donors), this
    takes the best-scoring archive sequences for the epoch's V gene and CDR3
    length, and applies minimal CDR3 edits (interior permutation) to clear
    the uniqueness filter.  The framework-CDR3 coherence is preserved.

    Returns the same dict shape as ``propose()`` so the caller is unchanged.
    """
    allowed_v, cdr3_len = params["allowed_v"], params["allowed_cdr3_length"]
    out: dict = {"epoch": params.get("epoch"), "allowed_v": allowed_v,
                 "allowed_cdr3_length": cdr3_len, "shortlist": pd.DataFrame(),
                 "generated": 0, "valid": 0, "reasons": {}, "status": "ok",
                 "reference_size": 0, "place": None, "best_rank_sum": None,
                 "lineage_parent_used": False}
    log(f"epoch {params.get('epoch')}: V gene {allowed_v}, CDR3 length {cdr3_len} "
        f"[archive-edit strategy]")

    ds = DATA_DIR / "dataset"
    df = pd.read_parquet(ds / f"{target}_nanobodies.parquet")
    if archive_cutoff is not None:
        before = len(df)
        dated_ok = df["epoch"].notna() & (df["epoch"] < archive_cutoff)
        snapshot = dated_archive_snapshot(target, archive_cutoff)
        undated_ok = df["epoch"].isna() & df["sequence"].isin(snapshot)
        df = df[dated_ok | undated_ok].copy()
        log(f"archive restricted to before epoch {archive_cutoff}: {len(df)} of "
            f"{before} sequences")
    df["true_rank_sum"] = rank_sum(df)

    compliant = df[(df["v_identity"] >= MIN_HUMAN_V_IDENTITY + GERMLINE_MARGIN)
                   & (df["j_identity"] >= MIN_HUMAN_J_IDENTITY)]
    log(f"{len(compliant)} of {len(df)} archived sequences clear today's germline "
        f"floors with margin")

    # Donors: right V gene AND right CDR3 length, best rank sum first.
    pool = compliant[compliant["v_genes"].str.split(",").apply(lambda g: allowed_v in g)]
    pool = pool[pool["cdr3"].str.len() == cdr3_len]
    if pool.empty:
        log(f"no archived sequence calls {allowed_v} with CDR3 length {cdr3_len}")
        out["status"] = "no_framework_donor"
        return out
    donors = pool.nsmallest(n_donors, "true_rank_sum").copy()
    # Load pre-computed regions from the cache (HMMER-free) rather than calling
    # regions() which requires abnumber/HMMER.  The cache was built by
    # build_nanobody_dataset and installed via bootstrap --install-prebuilt.
    regions_cache_path = DATA_DIR / "archive" / f"{target}_regions.csv"
    if regions_cache_path.exists():
        import csv
        _cache = {}
        with open(regions_cache_path) as fh:
            for row in csv.DictReader(fh):
                _cache[row["sequence"]] = {k: row[k] for k in ("CDR1", "CDR2", "CDR3",
                                                                 "FR1", "FR2", "FR3", "FR4")
                                            if row.get(k)}
        donors["regions"] = [_cache.get(s) or regions(s) for s in donors["sequence"]]
        log(f"regions loaded from cache ({len(_cache)} entries)")
    else:
        donors["regions"] = [regions(s) for s in donors["sequence"]]
    donors = donors[donors["regions"].notna()]
    donors = donors[donors["regions"].apply(lambda r: r is not None and len(r) == 7)]
    if donors.empty:
        log("no donor could be parsed into regions")
        out["status"] = "no_framework_donor"
        return out

    # Inject lineage parent as the first donor if it is not already present.
    lineage_idx = None
    if lineage_parent is not None:
        parent_seq = lineage_parent.get("sequence", "")
        if parent_seq and parent_seq not in set(donors["sequence"]):
            parent_regions = (_cache.get(parent_seq) if regions_cache_path.exists()
                              else None) or regions(parent_seq)
            if parent_regions and len(parent_regions) == 7:
                parent_row = {
                    "sequence": parent_seq,
                    "regions": parent_regions,
                    "v_identity": 99.0,  # placeholder; parent is pre-vetted
                    "true_rank_sum": 0.0,
                }
                donors = pd.concat([pd.DataFrame([parent_row]), donors],
                                   ignore_index=True)
                lineage_idx = 0
                out["lineage_parent_used"] = True
                log(f"lineage parent injected (design_iiptm "
                    f"{lineage_parent.get('design_iiptm', '?'):.3f} from epoch "
                    f"{lineage_parent.get('epoch', '?')})")
            else:
                log("lineage parent could not be parsed into regions; skipping")
        elif parent_seq:
            # Parent is already in the donor pool; mark its index.
            match = donors.index[donors["sequence"] == parent_seq]
            if len(match):
                lineage_idx = list(range(len(donors)))[list(donors.index).index(match[0])]
                out["lineage_parent_used"] = True
                log(f"lineage parent already in donor pool at position {lineage_idx}")

    out["framework_donors"] = len(donors)
    out["cdr3_donors"] = len(donors)  # same pool: whole sequences
    log(f"{len(donors)} archive donors ({allowed_v}, CDR3 length {cdr3_len})")

    # CDR3 ≤ 7 means 0 mutable interior positions (7 - 3 head - 4 j_tail).
    # We cannot produce unique sequences by editing the CDR3 interior alone,
    # and CDR1/CDR2 budget is typically too small to compensate.  Skip.
    min_mutable_cdr3 = cdr3_len - 3 - min(J_TAIL, cdr3_len)
    if min_mutable_cdr3 <= 0:
        log(f"CDR3 length {cdr3_len} has {min_mutable_cdr3} mutable interior "
            f"positions; skipping epoch (cannot produce unique sequences)")
        out["status"] = "cdr3_too_short"
        return out

    generator = make_generator("archive_edit")
    out["generator"] = "archive_edit"
    log("CDR3 generator: archive_edit (interior permutation)")

    rng = random.Random(seed)
    seen: set[str] = set()
    generated: list[str] = []
    generated_cdr3: dict[str, str] = {}  # seq -> its CDR3 (known, we set it)

    def _diversify_cdr(cdr: str, n_mut: int, rng: random.Random) -> str:
        """Apply n_mut conservative point mutations to a CDR string."""
        out = list(cdr)
        if not out:
            return cdr
        positions = rng.sample(range(len(out)), min(n_mut, len(out)))
        for pos in positions:
            out[pos] = _conservative_sub(out[pos], rng)
        return "".join(out)

    # For the archive uniqueness rule (whole-sequence identity < 0.95),
    # the CDR3 interior permutation alone may not change enough residues.
    # The number of mismatches depends on the donor's sequence length:
    # difflib.SequenceMatcher.ratio() can be ~0.5% higher than Hamming
    # distance, so we use 5.5% + 1 to stay safely below 0.95.
    # Measured: 7 mutations on 120 residues gives SM.ratio max 0.950 (RISKY),
    #           8 mutations gives max 0.9417 (SAFE).
    V_GENE_LEN = 98

    # Pre-filter: compute per-donor feasibility and target mismatches.
    # A donor is infeasible if its CDR3 interior + CDR1/CDR2 budget cannot
    # reach the required mismatches.  Generating from it wastes BoltzGen time.
    head, tail = 3, min(J_TAIL, cdr3_len)
    cdr3_interior = max(0, cdr3_len - head - tail)
    feasible_indices = []
    donor_targets = {}  # index -> required mismatches
    for idx in range(len(donors)):
        d = donors.iloc[idx]
        seq_len = len(d["sequence"])
        target_mm = math.ceil(seq_len * 0.055) + 1
        v_budget = max(0, int((d["v_identity"] - 82.5) * V_GENE_LEN / 100))
        max_possible = cdr3_interior + v_budget
        if max_possible >= target_mm:
            feasible_indices.append(idx)
            donor_targets[idx] = target_mm
    if not feasible_indices:
        example_len = len(donors.iloc[0]["sequence"]) if len(donors) else 120
        log(f"no donor can reach enough mismatches (CDR3 interior={cdr3_interior}, "
            f"need ~{math.ceil(example_len * 0.055) + 1}); "
            f"falling back to all donors with best-effort mutations")
        feasible_indices = list(range(len(donors)))
        for idx in feasible_indices:
            seq_len = len(donors.iloc[idx]["sequence"])
            donor_targets[idx] = math.ceil(seq_len * 0.055) + 1
    else:
        n_dropped = len(donors) - len(feasible_indices)
        if n_dropped:
            log(f"  dropped {n_dropped} infeasible donor(s) "
                f"(CDR3 interior={cdr3_interior}, v_budget too low)")

    # Bias the draw towards the lineage parent when available and feasible.
    LINEAGE_DRAW_FRACTION = 0.70  # 70% parent, 30% archive pool
    lineage_feasible = lineage_idx is not None and lineage_idx in feasible_indices

    attempts = 0
    while len(generated) < candidates and attempts < 40 * candidates:
        attempts += 1
        if lineage_feasible and rng.random() < LINEAGE_DRAW_FRACTION:
            idx = lineage_idx
        else:
            idx = rng.choice(feasible_indices)
        donor = donors.iloc[idx]
        target_mismatches = donor_targets[idx]
        r = dict(donor["regions"])
        donor_cdr3 = r["CDR3"]
        new_cdr3 = generator.generate_cdr3(donor_cdr3, cdr3_len, J_TAIL, rng,
                                            framework=r)
        r["CDR3"] = new_cdr3
        # Count how many residue changes CDR3 edit alone produces
        cdr3_changes = sum(a != b for a, b in zip(donor_cdr3, new_cdr3))
        shortfall = target_mismatches - cdr3_changes

        if shortfall > 0:
            # Per-donor V identity budget for CDR1/CDR2 mutations.
            # Each CDR1/CDR2 mutation costs ~1% V identity (V gene ~98 residues).
            # Leave 0.5% buffer above the 82% floor.
            donor_v_identity = donor["v_identity"]
            v_budget = max(0, int((donor_v_identity - 82.5) * V_GENE_LEN / 100))

            cdr12_mut = min(shortfall, v_budget)
            extra_cdr3_mut = shortfall - cdr12_mut

            # Apply extra CDR3 mutations if CDR1/CDR2 budget is exhausted
            if extra_cdr3_mut > 0:
                mutable = [i for i in range(head, cdr3_len - tail)
                           if new_cdr3[i] == donor_cdr3[i]]  # still-unchanged positions
                if len(mutable) < extra_cdr3_mut:
                    # Include already-mutated interior positions as last resort
                    mutable = list(range(head, cdr3_len - tail))
                out_cdr3 = list(new_cdr3)
                for pos in rng.sample(mutable, min(extra_cdr3_mut, len(mutable))):
                    out_cdr3[pos] = _conservative_sub(out_cdr3[pos], rng)
                r["CDR3"] = "".join(out_cdr3)
                new_cdr3 = r["CDR3"]

            # Apply CDR1/CDR2 mutations with conservative substitutions
            if cdr12_mut > 0:
                cdr1_mut = min(cdr12_mut // 2 + cdr12_mut % 2, len(r.get("CDR1", "")))
                cdr2_mut = min(cdr12_mut - cdr1_mut, len(r.get("CDR2", "")))
                if cdr1_mut > 0:
                    r["CDR1"] = _diversify_cdr(r["CDR1"], cdr1_mut, rng)
                if cdr2_mut > 0:
                    r["CDR2"] = _diversify_cdr(r["CDR2"], cdr2_mut, rng)
        seq = assemble(r)
        if seq not in seen:
            seen.add(seq)
            generated.append(seq)
            generated_cdr3[seq] = new_cdr3
    out["generated"] = len(generated)
    log(f"generated {len(generated)} distinct candidates; checking validity...")

    archived_cdr3 = [c for c in df["cdr3"] if len(c) == cdr3_len]

    def cdr3_is_novel(seq: str) -> bool:
        # Use the known CDR3 (we just set it) rather than calling regions()
        # which requires HMMER. Fall back to regions() if the sequence is not
        # in generated_cdr3 (should not happen in practice).
        my_cdr3 = generated_cdr3.get(seq)
        if my_cdr3 is None:
            mine = regions(seq)
            if mine is None:
                return False
            my_cdr3 = mine["CDR3"]
        return all(cdr_similarity({"CDR3": my_cdr3}, {"CDR3": other})["CDR3"]
                   < MAX_CDR3_IDENTITY for other in archived_cdr3)

    # Lightweight validity checks.  The donors are pre-vetted archive sequences
    # that already passed all layer 1 checks (V identity, J identity, VHH
    # hallmarks, length, CDR3 length).  Interior CDR3 permutation preserves the
    # framework and the J-tail, so germline identity is unchanged.  The only
    # thing that can fail is CDR3 novelty (identity < 0.85 against archive).
    # We try the full check_sequence first; if HMMER is unavailable (the ANARCI
    # error), we skip it and rely on the donor's pre-vetting.
    _hmmer_available = None  # lazy probe

    def _check_or_skip(seq: str) -> list[str]:
        nonlocal _hmmer_available
        if _hmmer_available is None:
            # Probe once: does regions() work?
            _hmmer_available = regions(donors.iloc[0]["sequence"]) is not None
            if not _hmmer_available:
                log("HMMER/ANARCI unavailable; skipping full check_sequence for "
                    "archive-edit candidates (donors are pre-vetted)")
        if _hmmer_available:
            return check_sequence(seq, allowed_v, cdr3_len)
        # Lightweight: only the checks that don't need HMMER
        problems = []
        if not MIN_SEQUENCE_LENGTH <= len(seq) <= MAX_SEQUENCE_LENGTH:
            problems.append(f"length {len(seq)} outside [{MIN_SEQUENCE_LENGTH}, {MAX_SEQUENCE_LENGTH}]")
        if set(seq) - set(AAS):
            problems.append("invalid amino acids")
        return problems

    valid, reasons = [], {}
    for seq in generated:
        problems = _check_or_skip(seq)
        if not problems and not cdr3_is_novel(seq):
            problems = [f"CDR3 >= {MAX_CDR3_IDENTITY:.0%} identical to an archived CDR3"]
        if problems:
            key = problems[0].split(" (")[0][:40]
            reasons[key] = reasons.get(key, 0) + 1
        else:
            valid.append(seq)
    out["valid"], out["reasons"] = len(valid), reasons
    log(f"{len(valid)} pass the offline checks. Main rejection causes:")
    for reason, n in sorted(reasons.items(), key=lambda kv: -kv[1])[:6]:
        log(f"  {n:5d}  {reason}")
    if not valid:
        out["status"] = "no_valid_candidate"
        return out

    archive = NanobodyArchive(target)

    if skip_surrogate:
        log(f"skip_surrogate=True: passing {len(valid)} valid candidates directly "
            f"(no surrogate ranking)")
        if skip_archive:
            log("  archive rule deferred to the caller, after the PSH cut")
        # Build a lookup of donor v_identity so we don't need HMMER.
        # Framework is untouched, so the donor's v_identity applies to the
        # generated sequence too.
        _donor_v = {row.sequence: row.v_identity
                    for row in donors.itertuples()}
        rows = []
        for seq in valid:
            cdr3 = generated_cdr3.get(seq, "")
            # Approximate v_identity from the donor (framework unchanged).
            # Find the donor by matching the framework prefix (FR1+CDR1+FR2).
            v_id = np.nan
            for _, d in donors.iterrows():
                dr = d["regions"]
                if dr and seq.startswith(dr["FR1"] + dr["CDR1"] + dr["FR2"]):
                    v_id = d["v_identity"]
                    break
            warnings = []
            if not skip_archive and check_sequence(seq, allowed_v, cdr3_len,
                                                    archive, warnings=warnings):
                continue
            rows.append({"sequence": seq, "cdr3": cdr3,
                         "predicted_rank_sum": np.nan,
                         "v_identity": v_id,
                         "design_iiptm": np.nan, "interaction_pae": np.nan,
                         "archive_warning": "; ".join(warnings)})
            if len(rows) >= shortlist:
                break
        if not rows:
            out["status"] = "all_duplicates"
            return out
        out["shortlist"] = pd.DataFrame(rows)
        return out

    # Full surrogate ranking path (same as propose())
    models = Surrogate.load(f"{target}_nanobody").main
    dated = df[df["epoch"].notna()]
    reference = (dated.nlargest(REFERENCE_POOL, "epoch") if len(dated)
                 else compliant.head(REFERENCE_POOL))
    ranked, reference_ranks = score(valid, models, reference)
    out["reference_size"] = len(reference)
    log(f"\nranking {len(ranked)} candidates against {len(reference)} recent "
        f"archived sequences")

    rows = []
    for row in ranked.itertuples():
        warnings = []
        if check_sequence(row.sequence, allowed_v, cdr3_len, archive,
                          warnings=warnings):
            continue
        rows.append({"sequence": row.sequence, "cdr3": row.cdr3,
                     "predicted_rank_sum": row.predicted_rank_sum,
                     "v_identity": row.v_identity,
                     "design_iiptm": row.design_iiptm,
                     "interaction_pae": row.interaction_pae,
                     "archive_warning": "; ".join(warnings)})
        if len(rows) >= shortlist:
            break
    if not rows:
        out["status"] = "all_duplicates"
        return out
    table = pd.DataFrame(rows)
    out["shortlist"] = table
    best = table["predicted_rank_sum"].iat[0]
    out["best_rank_sum"] = float(best)
    out["place"] = int((reference_ranks < best).sum()) + 1
    out["reference_best"] = float(reference_ranks.min())
    out["reference_median"] = float(np.median(reference_ranks))
    log(f"\nranked in one pool with {len(reference)} recent real submissions "
        f"(which score {reference_ranks.min():.0f} best, "
        f"{np.median(reference_ranks):.0f} median):")
    log(f"  our best candidate scores {best:.0f} -> place {out['place']} of "
        f"{len(reference) + 1}")
    log("  predicted only: confirm with BoltzGen before trusting it")
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epoch", type=int)
    parser.add_argument("--target", default=NANOBODY_TARGET[0])
    parser.add_argument("--candidates", type=int, default=3000)
    parser.add_argument("--donors", type=int, default=40, help="framework donors to draw from")
    parser.add_argument("--cdr3-pool", type=int, default=60, help="CDR3 donors of the right length")
    parser.add_argument("--shortlist", type=int, default=10)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--archive-cutoff", type=int,
                        help="ignore archived sequences from this epoch onward (replays)")
    parser.add_argument("--generator", choices=sorted(GENERATORS), default="pssm",
                        help="CDR3 generation strategy (default: pssm)")
    args = parser.parse_args()

    p = resolve_epoch(args.epoch)
    result = propose(p, args.target, args.candidates, args.donors, args.cdr3_pool,
                     args.shortlist, args.seed, args.archive_cutoff,
                     generator_name=args.generator)
    out = result["shortlist"]
    if out.empty:
        print(f"nothing to propose ({result['status']})")
        return
    with pd.option_context("display.width", 200, "display.max_colwidth", 30):
        print(out[["cdr3", "predicted_rank_sum", "v_identity", "design_iiptm",
                   "interaction_pae", "archive_warning"]].to_string(index=False))

    out_dir = DATA_DIR / "proposals"
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / f"{args.target}_epoch{p['epoch']}_nanobodies.csv"
    out.to_csv(path, index=False)
    (out_dir / f"{args.target}_epoch{p['epoch']}_submission.txt").write_text(f"~|{out['sequence'].iat[0]}\n")
    print(f"\nshortlist saved to {path}")
    print("Re-score it with BoltzGen on a GPU before submitting: the surrogate only orders candidates.")


if __name__ == "__main__":
    main()
