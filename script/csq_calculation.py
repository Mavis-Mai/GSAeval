"""CSQ component scores. Experimental diagnostics never change fitted weights."""
if __package__:
    from .csq_inputs import DEFAULT_VERSION, VERSIONS
    from .dtw_match import find_unique_top_matches, len_matrix, phase_matrix
    from .csq_sites import METRICS, site_scores
else:
    from csq_inputs import DEFAULT_VERSION, VERSIONS
    from dtw_match import find_unique_top_matches, len_matrix, phase_matrix
    from csq_sites import METRICS, site_scores

COMPONENTS = ["Coding-exon_number_score", "Phase_match_score", "Coding-exon_length_score",
              "Intron_site_score", "Total_length_score"]
WEIGHTS = {"plant": (0.238912, 0.202859, 0.183402, 0.214510, 0.160316),
           "animal": (0.046990, 0.317778, 0.331030, 0.146535, 0.157667)}
BASE = ["cdsA_number", "cdsB_number", *COMPONENTS, "CSQ"]


def score_columns(version):
    columns = list(BASE)
    if version in ("1.2", "2.0"):
        columns.extend(["Legacy_CSQ", "Legacy_Intron_site_score"])
    if version == "2.0":
        columns.extend(METRICS)
    return columns


def _diff(a, b):
    return abs(a-b) / max((a+b)/2, 1)


def _paths(a, b, k, legacy):
    seen = set()
    for index, make in enumerate((phase_matrix, len_matrix)):
        kwargs = {"legacy": legacy} if index else {}
        cost = make([x[index] for x in a], [x[index] for x in b], **kwargs)
        for path in find_unique_top_matches(cost, top_k=k):
            if path and tuple(path) not in seen:
                seen.add(tuple(path))
                yield path


def _components(a, b, path, real_sites):
    size = max(len(a), len(b))
    phases = matches = 0
    diffs = []
    for i, j in path:
        x, y = a[i], b[j]
        phases += x[0] == y[0]
        diffs.append(_diff(x[1], y[1]))
        for col in (2, 3):
            if real_sites:
                if (col == 2 and min(i, j) == 0) or (
                        col == 3 and (i == len(a)-1 or j == len(b)-1)):
                    continue
                if len(x[col]) != 2 or set(x[col]) - set("ACGT"):
                    continue
            matches += x[col] == y[col]
    # Keep the original order of floating point operations for legacy rounding.
    pms = 1 - (size-phases)/size
    cls = max(0., 1 - sum(diffs + [1]*(size-len(path)))/size)
    sites = 2*(size-int(real_sites))
    iss = 1 - (sites-matches)/sites if sites else 0.
    return pms, cls, iss


def _score(first, second, weight_type, version):
    a, b = first["cds"], second["cds"]
    if not a or not b:
        raise ValueError("CSQ requires nonempty CDS records")
    if version != "legacy" and a > b:
        a, b = b, a
    real_sites = version in ("1.2", "2.0")
    cns = max(0., 1-_diff(len(a), len(b)))
    tls = max(0., 1-_diff(first["cds_len"], second["cds_len"]))
    best = -1
    for path in _paths(a, b, 3 if real_sites else 1, version == "legacy"):
        values = (cns, *_components(a, b, path, real_sites), tls)
        total = sum(x*w for x, w in zip(values, WEIGHTS[weight_type]))
        if total > best:
            best, components = total, values
    if best < 0:
        raise ValueError("No valid CDS match")
    return dict(zip(BASE, [len(first["cds"]), len(second["cds"]),
                           *[round(float(x), 3) for x in (*components, best)]]))


def calc_csq(cdss_a, cdss_b, type, version=DEFAULT_VERSION, sites=None):
    if version not in VERSIONS:
        raise ValueError(f"Unknown algorithm version {version}")
    result = _score(cdss_a, cdss_b, type, version)
    if version in ("1.2", "2.0"):
        baseline = _score(cdss_a, cdss_b, type, "legacy")
        for col in ("CSQ", "Intron_site_score"):
            result["Legacy_"+col] = baseline[col]
    if version == "2.0":
        result.update(site_scores(cdss_a, cdss_b, sites))
    return result
