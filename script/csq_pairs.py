"""Shared pair output for two-species, batch and BUSCO analyses."""
import csv
from contextlib import ExitStack
from pathlib import Path

if __package__:
    from .csq_inputs import DEFAULT_VERSION, atomic_text
    from .csq_calculation import calc_csq, score_columns
else:
    from csq_inputs import DEFAULT_VERSION, atomic_text
    from csq_calculation import calc_csq, score_columns


def score_pairs(a_data, b_data, pairs, output, weight, version, busco=False):
    path = f"{output}.csq.tsv"
    seen = set()
    with ExitStack() as stack:
        def writer(filename, columns):
            stream = stack.enter_context(atomic_text(filename))
            obj = csv.DictWriter(stream, fieldnames=columns, delimiter="\t", lineterminator="\n")
            obj.writeheader()
            return obj

        keys = (["BUSCO"] if busco else []) + ["GeneA", "GeneB"]
        scores = writer(path, keys + score_columns(version) + ["Algorithm_version"])
        missing = stack.enter_context(atomic_text(str(output)+".unscored.tsv"))
        missing.write("GeneA\tGeneB\tMissing_in\n")
        if version == "2.0":
            if __package__:
                from .csq_sites import SITE_COLUMNS
            else:
                from csq_sites import SITE_COLUMNS
            sitefile = writer(str(output)+".sites.tsv", keys + SITE_COLUMNS)
        for gene, family, ref in pairs:
            refs = b_data.get(family, {}) if busco else b_data
            if gene not in a_data or ref not in refs:
                missing.write(f"{gene}\t{ref}\t{'query' if gene not in a_data else 'reference'}\n")
                continue
            names = {"GeneA": gene, "GeneB": ref}
            if busco:
                names["BUSCO"] = family
                seen.add(family)
            sites = []
            result = calc_csq(a_data[gene], refs[ref], weight, version, sites)
            scores.writerow({**names, **result, "Algorithm_version": version})
            for site in sites:
                sitefile.writerow({**names, **site})
    if version != "2.0":
        Path(str(output)+".sites.tsv").unlink(missing_ok=True)
    if busco:
        absent = [family for family in b_data if family not in seen]
        with atomic_text(Path(output).parent/"Missing_busco.id") as out:
            out.writelines(f"{family}\n" for family in absent)
        return path, absent
    return path


def csq_calculation2db(a_data, b_data, genelist, output, type, version=DEFAULT_VERSION):
    pairs = ((a, None, b) for a, b in genelist.iloc[:, :2].itertuples(index=False, name=None))
    return score_pairs(a_data, b_data, pairs, output, type, version)


def csq_calculation(a_data, busco_data, genelist, output, type, version=DEFAULT_VERSION):
    pairs = ((gene, family, ref) for gene, family in genelist.itertuples(index=False, name=None)
             for ref in busco_data.get(family, {}))
    return score_pairs(a_data, busco_data, pairs, output, type, version, busco=True)


def csq_calculation_genepairs(a_data, busco_data, genepair, output, type, version=DEFAULT_VERSION):
    return score_pairs(a_data, busco_data, genepair.itertuples(index=False, name=None),
                       output, type, version, busco=True)
