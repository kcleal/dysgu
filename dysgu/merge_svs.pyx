# cython: language_level=3

from __future__ import absolute_import

from multiprocessing import Pool

import numpy as np
import random
from collections import defaultdict
import networkx as nx
from dysgu import consensus
from dysgu.map_set_utils cimport is_reciprocal_overlapping, EventResult
from dysgu.map_set_utils import echo
from cython.operator import dereference
from functools import cmp_to_key
from superintervals import IntervalMap


ctypedef EventResult EventResult_t

np.random.seed(0)
random.seed(0)


def get_chrom_key(ei):
    if ei.chrA != ei.chrB:
        return min(ei.chrA, ei.chrB), max(ei.chrA, ei.chrB)
    return ei.chrA


def _exact_twin(ei, ej):
    # Same locus and type; used to diagnose why identical events escape merging
    return (ei.chrA == ej.chrA and ei.chrB == ej.chrB and
            ei.posA == ej.posA and ei.posB == ej.posB and
            ei.svtype == ej.svtype and ei.svlen == ej.svlen)


class EventCanonicaliser:
    """
    Canonicalise inter-chrom events so that chrA/posA always refer to the
    lexicographically smaller chromosome (to match get_chrom_key()).
    """
    @staticmethod
    def canonicalise(e):
        chrA = EventCanonicaliser._get(e, "chrA", None)
        chrB = EventCanonicaliser._get(e, "chrB", None)
        if not chrA or not chrB or chrA == chrB:
            return e
        min_chr = min(chrA, chrB)
        max_chr = max(chrA, chrB)
        if chrA == min_chr and chrB == max_chr:
            return e

        EventCanonicaliser._swap(e, "chrA", "chrB")
        EventCanonicaliser._swap(e, "posA", "posB")
        EventCanonicaliser._swap(e, "cipos95A", "cipos95B")
        EventCanonicaliser._swap(e, "preciseA", "preciseB")
        EventCanonicaliser._swap(e, "ciend95A", "ciend95B")
        EventCanonicaliser._swap(e, "contig", "contig2")
        EventCanonicaliser._swap(e, "contig_cigar", "contig2_cigar")
        EventCanonicaliser._swap(e, "contig_ref_start", "contig2_ref_start")
        EventCanonicaliser._swap(e, "contig_ref_end", "contig2_ref_end")
        EventCanonicaliser._swap(e, "contig_lc", "contig2_lc")
        EventCanonicaliser._swap(e, "contig_rc", "contig2_rc")
        EventCanonicaliser._swap(e, "contig_left_weight", "contig2_left_weight")
        EventCanonicaliser._swap(e, "contig_right_weight", "contig2_right_weight")
        EventCanonicaliser._swap(e, "left_ins_seq", "right_ins_seq")

        jt = EventCanonicaliser._get(e, "join_type", None)
        if jt is not None:
            EventCanonicaliser._set(e, "join_type", EventCanonicaliser._flip_ct(jt))

        return e

    @staticmethod
    def _is_dict(e):
        return isinstance(e, dict)

    @staticmethod
    def _get(e, k, default=None):
        if isinstance(e, dict):
            return e.get(k, default)
        return getattr(e, k, default)

    @staticmethod
    def _set(e, k, v):
        if isinstance(e, dict):
            e[k] = v
        else:
            setattr(e, k, v)

    @staticmethod
    def _swap(e, k1, k2):
        if isinstance(e, dict):
            in1, in2 = (k1 in e), (k2 in e)
            if not (in1 or in2):
                return
            if in1 and in2:
                e[k1], e[k2] = e[k2], e[k1]
            elif in1 and not in2:
                e[k2] = e[k1]
                del e[k1]
            else:  # in2 and not in1
                e[k1] = e[k2]
                del e[k2]
        else:
            if not (hasattr(e, k1) and hasattr(e, k2)):
                return
            v1 = getattr(e, k1)
            v2 = getattr(e, k2)
            setattr(e, k1, v2)
            setattr(e, k2, v1)

    @staticmethod
    def _flip_ct(ct):
        if not ct or "to" not in ct:
            return ct
        a, b = ct.split("to", 1)
        return f"{b}to{a}"


def compare_subset(potential, max_dist, max_comparisons, same_sample):
    tmp_list = defaultdict(list)
    cdef int idx, jdx, dist1, ci_a, start, stop
    cdef int half_d = <int>(max_dist * 0.5)
    for idx in range(len(potential)):
        ei = potential[idx]
        chrom_key = get_chrom_key(ei)
        tmp_list[chrom_key].append((ei.posA - ei.cipos95A - max_dist, ei.posA + ei.cipos95A + max_dist, idx))
        if ei.chrA == ei.chrB and ei.svlen > half_d:
            tmp_list[chrom_key].append(
                (ei.posB - ei.cipos95B - max_dist, ei.posB + ei.cipos95B + max_dist, idx))

    si_sets = {}
    for k, v in tmp_list.items():
        iset = IntervalMap()
        for start, stop, idx in v:
            iset.add(start, stop, idx)
        iset.build()
        si_sets[k] = iset

    for idx in range(len(potential)):
        ei = potential[idx]
        # ols = nc2[get_chrom_key(ei)].allOverlappingIntervals(ei.posA, ei.posA + 1)
        ols = si_sets[get_chrom_key(ei)].search_values(ei.posA, ei.posA + 1)
        # echo(ols, ols2)
        ols = [i for i in set(ols) if i != idx]
        if len(ols) > max_comparisons:
            # Per-event seeded shuffle: deterministic across --procs and processes
            # (global random state differs between parent and spawned workers)
            random.Random(idx).shuffle(ols)
            ols = ols[:max_comparisons]
        for jdx in ols:
            ej = potential[jdx]
            yield ei, ej, idx, jdx


cdef float jaccard_similarity(set1, set2):
    if not set1 or not set2:
        return 0
    intersection = len(set1.intersection(set2))
    union = len(set1.union(set2))
    return intersection / union if union != 0 else 0


cpdef get_consensus_seqs(ei, ej):
    ci = ei.contig
    ci2 = ei.contig2
    ci_alt = ei.variant_seq
    if isinstance(ci_alt, str):
        if len(ci_alt) == 1 or (len(ci_alt) > 0 and ci_alt[0] in "<."):
            ci_alt = ""
    cj = ej.contig
    cj2 = ej.contig2
    cj_alt = ej.variant_seq
    if isinstance(cj_alt, str):
        if len(cj_alt) == 1 or (len(cj_alt) > 0 and cj_alt[0] in "<."):
            cj_alt = ""

    any_contigs_to_check = any((ci, ci2, ci_alt)) and any((cj, cj2, cj_alt))
    return any_contigs_to_check, ci, ci2, ci_alt, cj, cj2, cj_alt


def contig_pairs_iter(ci, ci2, ci_alt, cj, cj2, cj_alt):
    if ci and cj:
        yield ci, cj
    if ci2 and cj2:
        yield ci2, cj2
    if ci2 and cj:
        yield ci2, cj
    if ci and cj2:
        yield ci, cj2
    if ci_alt and cj:
        yield ci_alt, cj
    if ci_alt and cj2:
        yield ci_alt, cj2
    if ci and cj_alt:
        yield ci, cj_alt
    if ci2 and cj_alt:
        yield ci2, cj_alt
    if ci_alt and cj_alt:
        yield ci_alt, cj_alt


cdef int matches_with_max_gap(char *c_cigar, int max_gap, float gaps_tol ):
    # get matching bases, and filter large alignment gaps
    cdef:
        int matches = 0
        int gaps = 0
        int num = 0  # To accumulate the number as we parse through the string
        char op

    while dereference(c_cigar):
        if b'0' <= dereference(c_cigar) <= b'9':
            # Convert digit char to int and accumulate
            num = num * 10 + (dereference(c_cigar) - 48 )
        else:
            op = dereference(c_cigar)
            if op == b'D' or op == b'I':
                if num > max_gap:
                    # echo('max gap', num)
                    return 0
                gaps += num
            if op == b'M':
                matches += num
            num = 0
        c_cigar += 1
    if matches and <float>gaps / <float>matches > gaps_tol:
        # echo('gaps vs matches', gaps / matches)
        return 0
    return matches


cdef bint bad_insertion_coverage(char *c_cigar, seq, bint is_query, float ins_gap_tol):
    # Count the matching bases over the lowercase 'insertion' seq only
    cdef:
        int seq_index = 0
        int matches = 0
        int gaps = 0
        int num = 0
        int i
        char op

    while dereference(c_cigar):
        if b'0' <= dereference(c_cigar) <= b'9':
            num = num * 10 + (dereference(c_cigar) - 48)
        else:
            op = dereference(c_cigar)
            if op == b'D' or op == b'I':
                if seq[seq_index].islower():
                    gaps += num
                if op == b'D' and not is_query:
                    seq_index += num
            if op == b'M':
                for i in range(seq_index, seq_index + num):
                    if seq[i].islower():
                        matches += 1
                seq_index += num
            num = 0
        c_cigar += 1
    if not matches or <float> gaps / <float> matches > ins_gap_tol:
        # echo('ins cov', gaps, matches)
        return <bint>True
    return <bint>False


cdef bint bad_alignment(alignment, ei, ej, v, paired_end,
                        float soft_clip_tol, float ins_gap_tol, float gaps_tol,
                        int max_gap):
    # Check if alignment is consistent. ej is optional
    if not alignment:
        return True

    qs = alignment.query_begin
    qe = alignment.query_end + 1  # SSW end is inclusive
    qlen = len(v[0])
    tlen = len(v[1])
    ts = alignment.target_begin
    te = alignment.target_end_optimal + 1  # SSW end is inclusive

    q_right_clip = qlen - qe
    t_right_clip = tlen - te

    if not paired_end:
        soft_clip_tolerance = max(10, min(qlen, tlen) * soft_clip_tol)
        matches_threshold = min(qlen, tlen) * 0.6
        ins_cov = 0.8
    else:
        soft_clip_tolerance = 10
        matches_threshold = min(qlen, tlen) * 0.5
        ins_cov = 0.9

    cdef bytes t = alignment.cigar.encode('utf8')
    cdef char *c_cigar = t

    # Skip alignments with larger gaps or not many matching bases
    cdef int matches = matches_with_max_gap(c_cigar, max_gap, gaps_tol)
    if matches == 0 or matches < matches_threshold:
        # echo('no match threshold', matches)
        return True

    # Keep if aligned inserted bases ~ svlen
    if (ei.svtype == "INS" and ei.spanning > 0) or (ej and ej.svtype == "INS" and ej.spanning > 0):
        a_into_b = True
        b_into_a = True
        if ei.svtype == "INS" and ei.spanning > 0:
            ei_ins_count = len([i for i in v[0][qs:qe] if i.islower()])
            if ei_ins_count / ei.svlen < ins_cov:
                a_into_b = False
            elif bad_insertion_coverage(c_cigar, v[0][qs:qe], <bint>True, ins_gap_tol):
                a_into_b = False
        if ej:
            if ej.svtype == "INS" and ej.spanning > 0:
                ej_ins_count = len([i for i in v[1][ts:te] if i.islower()])
                if bad_insertion_coverage(c_cigar, v[1][ts:te], <bint>False, ins_gap_tol):
                    b_into_a = False
                elif ej_ins_count / ej.svlen < ins_cov:
                    b_into_a = False
            if not a_into_b and not b_into_a:
                # echo('not a into b')
                return True

    # Keep, if one sequence is more or less completely aligned to the other
    if qs < soft_clip_tolerance and q_right_clip < soft_clip_tolerance:
        return False
    if ts < soft_clip_tolerance and t_right_clip < soft_clip_tolerance:
        return False

    if qs > soft_clip_tolerance:
        if q_right_clip > soft_clip_tolerance:
            # echo('tol 1')
            return True
        if ts > soft_clip_tolerance:
            # echo('tol 1b', ts, soft_clip_tolerance)
            return True

    if ts > soft_clip_tolerance:
        if t_right_clip > soft_clip_tolerance:
            # echo('tol 3')
            return True
        if qs > soft_clip_tolerance:
            # echo('tol 4')
            return True

    if q_right_clip > soft_clip_tolerance:
        if qs > soft_clip_tolerance:
            # echo('tol 5')
            return True
        if t_right_clip > soft_clip_tolerance:
            # echo('tol 6')
            return True

    if t_right_clip > soft_clip_tolerance:
        if ts > soft_clip_tolerance:
            # echo('tol 7')
            return True
        if q_right_clip > soft_clip_tolerance:
            # echo('tol 8')
            return True

    return False  # ok


def process_contig_alignments(ci, ci2, ci_alt, cj, cj2, cj_alt, ei, ej, paired_end, idx, jdx, same_sample):
    cdef float soft_clip_tol, ins_gaps_tol, gaps_tol
    cdef int max_gap
    if ei.type == "nanopore" or ej.type == "nanopore":
        soft_clip_tol = 0.05
        ins_gaps_tol = 0.08
        gaps_tol = 0.07
        max_gap = 14
    else:
        soft_clip_tol = 0.04
        ins_gaps_tol = 0.05
        gaps_tol = 0.05
        max_gap = 12

    for v in contig_pairs_iter(ci, ci2, ci_alt, cj, cj2, cj_alt):
        if not v[0] or not v[1]:
            continue
        if same_sample:
            res = consensus.check_contig_match(v[0], v[1], return_int=False)
            # echo(res)
            if bad_alignment(res, ei, ej, v, paired_end, soft_clip_tol, ins_gaps_tol, gaps_tol, max_gap):
                # echo('bad alignment')
                break
            # echo("---->MERGED3", ei.svlen, ej.svlen, ei.svtype, (idx, jdx))
            return idx, jdx

        elif consensus.check_contig_match(v[0], v[1], return_int=True):
            return idx, jdx


def enumerate_events(G, potential, max_dist, try_rev, tree, paired_end=False, rel_diffs=False, diffs=15,
                     same_sample=True, aggressive_ins_merge=False, debug=False, max_comparisons=20, procs=1):
    event_iter = compare_subset(potential, max_dist, max_comparisons, same_sample)

    seen, disjoint_edges = set(), set()
    out_edges = defaultdict(int)

    avg_su_thresh = max(np.median([i.su for i in potential]) * 0.4, 10)

    ins_like = {"INS", "DUP", "TRA"}
    job = []
    pool = Pool(procs) if procs > 1 else None

    def add_contig_edge(a, b):
        # Contig alignment verifies the sequences are similar, but in tandem
        # repeats contigs from very different-sized events align end-to-end.
        # When both sizes are trustworthy (svlen_precise) and discordant, keep
        # the edge but make it weak so forbidden pairs can still be separated.
        ea, eb = potential[a], potential[b]
        strong = True
        if same_sample and ea.chrA == eb.chrA and ea.chrB == eb.chrB and \
                ea.svlen_precise and eb.svlen_precise:
            ml = max(int(ea.svlen), int(eb.svlen))
            if ml > 0 and min(int(ea.svlen), int(eb.svlen)) / ml < 0.5:
                strong = False
        G.add_edge(a, b, loci_same=strong)

    try:
        for ei, ej, idx, jdx in event_iter:

            if len(job) > 1000:
                if procs == 1:
                    for item in job:
                        edge = process_contig_alignments(*item)
                        if not edge:
                            continue
                        out_edges[edge[0]] += 1
                        out_edges[edge[1]] += 1
                        add_contig_edge(edge[0], edge[1])
                else:
                    for edge in pool.starmap(process_contig_alignments, job):
                        if not edge:
                            continue
                        out_edges[edge[0]] += 1
                        out_edges[edge[1]] += 1
                        add_contig_edge(edge[0], edge[1])
                job = []

            i_id, j_id = ei.event_id, ej.event_id

            id_key = (min(idx, jdx), max(idx, jdx))
            idx, jdx = id_key

            if id_key in seen:
                continue

            if same_sample and _exact_twin(ei, ej):
                seen.add(id_key)
                out_edges[idx] += 1
                out_edges[jdx] += 1
                G.add_edge(idx, jdx, loci_same=True)
                continue

            if not same_sample and ei.svtype != ej.svtype:
                seen.add(id_key)
                continue
            if same_sample and \
                ei.su > avg_su_thresh and ej.su > avg_su_thresh and \
                ei.spanning > 0 and ej.spanning > 0 and \
                ei.svlen != ej.svlen and \
                not (paired_end and ei.svtype in ins_like and ej.svtype in ins_like) and \
                not (paired_end and ei.svtype == "SKIP" and ej.svtype == "SKIP" and ei.supp == 0 and ej.supp == 0):
                # For PE insertion-like or split-read-less SKIP events the span is a
                # pseudo-span of discordant pairs, so differing svlen does not imply
                # different alleles; let the l_ratio rule below decide
                seen.add(id_key)
                disjoint_edges.add(id_key)
                continue

            # Never merge two events from the same sample in cross-sample mode
            if not same_sample and ei.sample == ej.sample:
                seen.add(id_key)
                disjoint_edges.add(id_key)
                continue

            if (same_sample and i_id == j_id) or \
                (same_sample and (out_edges[idx] > 250 or out_edges[jdx] > 250)) or \
                (not same_sample and (out_edges[idx] > 10 or out_edges[jdx] > 10)):
                    seen.add(id_key)
                    continue

            seen.add(id_key)

            intra = ei.chrA == ej.chrA and ei.chrB == ej.chrB

            if not intra:
                out_edges[idx] += 1
                out_edges[jdx] += 1
                G.add_edge(idx, jdx)
                continue

            if ei.type != ej.type and (ei.type == 'pe' or ej.type == 'pe'):
                out_edges[idx] += 1
                out_edges[jdx] += 1
                continue

            # For long reads a DEL and an INS at the same locus are different
            # alleles (possibly on different haplotypes); do not merge them.
            if not paired_end and same_sample and \
                    ((ei.svtype == "DEL" and ej.svtype == "INS") or
                     (ei.svtype == "INS" and ej.svtype == "DEL")):
                seen.add(id_key)
                disjoint_edges.add(id_key)
                continue

            # qnames can collide by chance across different BAMs, so this heuristic
            # is only meaningful within a single sample.
            if same_sample and ei.spanning > 0 and ej.spanning > 0 and not paired_end:
                if jaccard_similarity(ei.qnames, ej.qnames) > 0.1:
                    disjoint_edges.add(id_key)
                    continue

            if ei.posA == ej.posA and ei.svtype == ej.svtype and ei.svlen == ej.svlen:
                out_edges[idx] += 1
                out_edges[jdx] += 1
                G.add_edge(idx, jdx, loci_same=True)
                continue

            any_contigs_to_check, ci, ci2, ci_alt, cj, cj2, cj_alt = get_consensus_seqs(ei, ej)

            if paired_end:
                overlap = min(ei.posB, ej.posB) - max(ei.posA, ej.posA)
                if ei.spanning > 0 and ej.spanning > 0 and overlap <= 0 and ei.svtype != "INS":
                    disjoint_edges.add(id_key)
                    continue

            if (same_sample and ei.svtype == "DEL" and ei.su < 3 and ej.su < 3 and
                    not any_contigs_to_check and ei.spanning == 0 and ej.spanning == 0 and ei.sc == 0 and ej.sc == 0):
                continue

            ml = max(int(ei.svlen), int(ej.svlen))
            if ml == 0 and ei.svtype != 'TRA':
                continue

            l_ratio = min(int(ei.svlen), int(ej.svlen)) / ml if ml else 1

            if paired_end:  # Merge insertion-like sequences aggressively
                ei_ins_like = ei.svtype in ins_like
                ej_ins_like = ej.svtype in ins_like
                recpi_overlap = is_reciprocal_overlapping(ei.posA, ei.posB, ej.posA, ej.posB)
                if ei_ins_like and ej_ins_like and abs(ei.posA - ej.posA) < 50 and (ei.spanning == 0 and ej.spanning == 0 and ei.remap_score == 0 and ej.remap_score == 0):
                    out_edges[idx] += 1
                    out_edges[jdx] += 1
                    G.add_edge(idx, jdx, loci_same=False)
                    continue
                elif recpi_overlap and ei.svtype == "DEL" and ej.svtype == "DEL" and ei.remap_score > 0 and ej.remap_score > 0:
                    out_edges[idx] += 1
                    out_edges[jdx] += 1
                    G.add_edge(idx, jdx, loci_same=False)
                    continue

            # Loci are similar, check contig match or reciprocal overlap
            if not any_contigs_to_check:
                one_is_imprecise = (not ei.preciseA or not ei.preciseB or not ei.svlen_precise or
                                    not ej.preciseA or not ej.preciseB or not ej.svlen_precise)
                if ml > 0 and (l_ratio > 0.5 or (one_is_imprecise and l_ratio > 0.3)):
                    out_edges[idx] += 1
                    out_edges[jdx] += 1
                    G.add_edge(idx, jdx, loci_same=False)
                    continue
                elif ei.svtype == 'TRA' or ej.svtype == 'TRA':
                    out_edges[idx] += 1
                    out_edges[jdx] += 1
                    G.add_edge(idx, jdx, loci_same=False)
            # Defer contig alignments to batched flushes in ALL modes. Processing
            # them inline for procs==1 changes edge-insertion order into G (and
            # hence merge tie-breaks) versus the pooled path.
            job.append(
                (ci, ci2, ci_alt, cj, cj2, cj_alt, ei, ej, paired_end, idx, jdx, same_sample)
            )

        if job:
            if procs > 1:
                results = pool.starmap(process_contig_alignments, job)
            else:
                results = [process_contig_alignments(*item) for item in job]
            for edge in results:
                if not edge:
                    continue
                out_edges[edge[0]] += 1
                out_edges[edge[1]] += 1
                add_contig_edge(edge[0], edge[1])
    finally:
        if pool is not None:
            pool.close()
            pool.join()

    return G, disjoint_edges


def split_graph_by_forbidden_edges(G, forbidden_pairs):
    """Separate forbidden node pairs by removing edges.

    This is the minimum-multicut problem; instances here are small (components
    are capped at ~50 nodes), so a greedy loop of single-pair min-cuts
    (max-flow) with strength-weighted edges is near-optimal in practice.
    loci_same (contig-verified/identical-loci) edges are weighted heavily so
    they are only cut when no cheaper cut separates the pair; the exact-twin
    rejoin in merge_events is the backstop when they are cut anyway.
    """
    STRONG_W = 10 ** 6  # loci_same edges: cut only as a last resort
    work_graph = G.copy()
    for u, v, attr in work_graph.edges(data=True):
        work_graph[u][v]['capacity'] = STRONG_W if attr.get('loci_same') else 1

    def components_info():
        comp_root = {}
        comp_size = {}
        is_star = {}
        for comp in nx.connected_components(work_graph):
            root = min(comp)
            size = len(comp)
            star = size > 3 and max(dict(work_graph.degree(comp)).values(), default=0) == size - 1
            for n in comp:
                comp_root[n] = root
                comp_size[n] = size
                is_star[n] = star
        return comp_root, comp_size, is_star

    pending = sorted({(min(a, b), max(a, b)) for a, b in forbidden_pairs})
    while pending:
        comp_root, comp_size, is_star = components_info()
        progressed = False

        for a, b in pending:
            if a not in work_graph or b not in work_graph:
                continue
            if comp_root.get(a) != comp_root.get(b):
                continue  # already separated
            if comp_size.get(a, 0) > 50 or comp_size.get(a, 0) == 3 or is_star.get(a, False):
                continue  # exemptions: leave the component as one group
            if not nx.has_path(work_graph, a, b):
                continue
            cut_value, (reach, non_reach) = nx.minimum_cut(work_graph, a, b)
            if cut_value <= 0:
                continue
            cut_edges = [(u, v) for u in reach for v in work_graph[u] if v in non_reach]
            if not cut_edges:
                continue
            work_graph.remove_edges_from(cut_edges)
            progressed = True
        if not progressed:
            break
        comp_root, _, _ = components_info()
        pending = [p for p in pending if comp_root.get(p[0]) == comp_root.get(p[1])]

    return [work_graph.subgraph(c).copy() for c in nx.connected_components(work_graph)]


def srt_func(item1, item2):
    support1 = item1.su + (3 * item1.spanning)
    support2 = item2.su + (3 * item2.spanning)
    if item1.svtype != item2.svtype:
        # INS types for paired-end data are often incorrect compared to e.g. DUP/DEL calls, so down weight them
        if item1.svtype in 'INSTRABND' and item1.type == 'pe':
            support1 /= 2
        elif item2.svtype in 'INSTRABND' and item2.type == 'pe':
            support2 /= 2
    if support1 > support2:
        return -1
    elif support2 > support1:
        return 1

    # If supports are equal, compare svlen
    if item1.svlen > item2.svlen:
        return -1
    elif item2.svlen > item1.svlen:
        return 1
    return 0  # If everything is equal


cdef void take_allele(w0, item):
    # An allele is a position, a size and the sequences, so these must all come from the same event
    w0.svlen = item.svlen
    if w0.svtype in ("DEL", "DUP", "INS") and w0.chrA == item.chrA:
        w0.posA = item.posA
        w0.posB = item.posB
        w0.ref_seq = item.ref_seq
        w0.variant_seq = item.variant_seq


def merge_events(potential, max_dist, tree, paired_end=False, try_rev=False, pick_best=False, add_partners=False,
                 rel_diffs=False, diffs=15, same_sample=True, debug=False, min_size=0, aggressive_ins_merge=False,
                 skip_imprecise=False, max_comparisons=100, procs=1):
    """Try and merge similar events, use overlap of both breaks points
    """
    # p = []
    # for ei in potential:
    #     if ei.chrA != "chr7" or abs(ei.posA - 116771655) > 10:
    #         continue
    #     #echo('pos in merge', ei.posA)
    #     p.append(ei)
    # potential = p

    max_dist = max_dist / 2
    if len(potential) <= 1:
        return potential
    for ei in potential:
        if ei.chrA != ei.chrB:
            EventCanonicaliser.canonicalise(ei)

    # Cluster events on graph
    G = nx.Graph()
    # Force-link exact duplicate loci before enumerate_events: the hot-locus guards
    # there (out_edges cap, max_comparisons truncation) can otherwise drop the edge
    # between identical events from the same component
    exact_groups = defaultdict(list)
    for idx0, ei0 in enumerate(potential):
        exact_groups[(ei0.chrA, ei0.posA, ei0.chrB, ei0.posB, ei0.svtype, ei0.svlen)].append(idx0)
    exact_twin_groups = [v for v in exact_groups.values() if len(v) > 1]
    for idxs0 in exact_twin_groups:
        for other0 in idxs0[1:]:
            G.add_edge(idxs0[0], other0, loci_same=True)
    G, forbidden_edges = enumerate_events(G, potential, max_dist, try_rev, tree, paired_end, rel_diffs, diffs, same_sample,
                        aggressive_ins_merge=aggressive_ins_merge,
                        debug=debug, max_comparisons=max_comparisons, procs=procs)
    # for x, y in forbidden_edges:
    #     echo('forbidden edge', (x, y), potential[x].svlen, potential[y].svlen)
    found = []
    for idx, item in enumerate(potential):  # Add singletons, non-merged
        if not G.has_node(idx):
            found.append(item)

    # Try and merge SVs with identical breaks, then merge ones with less accurate breaks - this helps prevent
    # over merging SVs that are close together
    components = split_graph_by_forbidden_edges(G, forbidden_edges)
    if exact_twin_groups:
        # Forbidden-edge cuts are allowed to sever any edge along a BFS path; rejoin
        # components that exact twins were split across so identical events still merge
        comp_of = {}
        for ci, grp in enumerate(components):
            for n in grp:
                comp_of[n] = ci
        parent = list(range(len(components)))

        def _find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        rejoined = False
        for idxs0 in exact_twin_groups:
            if not all(i in comp_of for i in idxs0):
                continue
            root0 = _find(comp_of[idxs0[0]])
            for other0 in idxs0[1:]:
                root1 = _find(comp_of[other0])
                if root1 != root0:
                    parent[root1] = root0
                    rejoined = True
        if rejoined:
            regrouped = defaultdict(list)
            for ci, grp in enumerate(components):
                regrouped[_find(ci)].extend(grp)
            components = list(regrouped.values())
    #node_to_event = {i.event_id: i for i in potential}
    cdef int k
    for grp in components:

        best = [potential[n] for n in grp]

        best.sort(key=cmp_to_key(srt_func), reverse=False)
        w0 = best[0]

        # echo('merge groups', [i for i in best])
        # echo([(b.svlen, b.su, b.svtype) for b in best], w0.svtype, w0.svlen)
        if not pick_best:
            weight = w0.pe + w0.supp + w0.spanning
            spanned = bool(w0.spanning)
            if w0.svlen_precise >= 0:
                remapped = bool(not w0.svlen_precise and w0.remap_score > 0)
            else:
                remapped = False
            add_contig_a = bool(not w0.contig)  # True when contigA is missing from main event
            new_a = ""
            add_contig_b = bool(not w0.contig2)
            new_b = ""
            svt = w0.svtype
            sqc = w0.sqc
            best_var_seq = w0.variant_seq
            for k in range(1, len(best)):
                item = best[k]
                if w0.qnames is not None and item.qnames is not None:
                    w0.qnames |= item.qnames
                w0.pe += item.pe
                w0.supp += item.supp
                w0.sc += item.sc
                w0.su += item.su
                w0.NP += item.NP
                w0.block_edge += item.block_edge
                w0.plus += item.plus
                w0.minus += item.minus
                w0.spanning += item.spanning
                w0.n_small_tlen += item.n_small_tlen
                matching_svtypes = svt == item.svtype

                if item.maxASsupp > w0.maxASsupp:
                    w0.maxASsupp = item.maxASsupp
                if item.svtype == "DEL" and matching_svtypes:
                    if not spanned:
                        if item.spanning or (w0.remap_score == 0 and w0.svlen < min_size and w0.svlen < item.svlen):
                            take_allele(w0, item)
                elif item.svtype == "INS" and svt in {"INS","DUP","TRA","INV"}:
                    if not spanned:
                        if item.spanning:
                            take_allele(w0, item)
                        elif w0.remap_score == 0 and w0.svlen < min_size and w0.svlen < item.svlen:
                            w0.svlen = item.svlen
                            w0.svtype = item.svtype
                            if best_var_seq:
                                best_var_seq = None
                                w0.variant_seq = None
                        if best_var_seq is None and isinstance(item.variant_seq, str) and \
                                abs(int(item.svlen) - int(w0.svlen)) < 20:
                            take_allele(w0, item)
                            best_var_seq = item.variant_seq
                        if w0.posA == w0.posB < item.posB and abs(int(item.svlen) - int(w0.svlen)) < 20:
                            w0.posB = item.posB
                if item.sqc != -1 and sqc == 1:
                    w0.sqc = item.sqc
                    sqc = item.sqc
                # Average weight these
                wt = item.pe + item.supp + item.spanning
                denom = weight + wt
                def norm_vals(a, wt_a, b, wt_b, denom):
                    if denom > 0 and a is not None and b is not None:
                        return ((a * wt_a) + (b * wt_b)) / denom
                    return a
                if denom > 0:
                    w0.MAPQsupp = norm_vals(w0.MAPQsupp, weight, item.MAPQsupp, wt, denom)
                    w0.MAPQpri = norm_vals(w0.MAPQpri, weight, item.MAPQpri, wt, denom)
                    w0.NMpri = norm_vals(w0.NMpri, weight, item.NMpri, wt, denom)
                    w0.NMsupp = norm_vals(w0.NMsupp, weight, item.NMsupp, wt, denom)
                if add_contig_a and matching_svtypes and item.contig and len(item.contig) > len(new_a):
                    new_a = item.contig
                if add_contig_b and matching_svtypes and item.contig2 and len(item.contig2) > len(new_b):
                    new_b = item.contig2
            if add_contig_a and new_a:
                w0.contig = new_a
            if add_contig_b and new_b:
                w0.contig2 = new_b
        if add_partners:
            if not w0.partners:
                w0.partners = [i.event_id for i in best[1:]]
            else:
                w0.partners += [i.event_id for i in best[1:]]
        found.append(w0)

    return found
