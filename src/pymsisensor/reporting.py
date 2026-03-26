"""Writers for upstream-style tabular outputs."""

from __future__ import annotations

import json
import os

from .models import Locus, MSIResult


def _ensure_parent(path: str) -> None:
    parent = os.path.dirname(path)
    if parent:
        os.makedirs(parent, exist_ok=True)


def write_scan_output(loci: list[Locus], output_path: str) -> None:
    """Write scan output in a tabular upstream-inspired schema."""

    _ensure_parent(output_path)
    with open(output_path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write("\t".join(Locus.header()) + "\n")
        for locus in loci:
            handle.write("\t".join(locus.to_row()) + "\n")


def write_msi_outputs(result: MSIResult, output_prefix: str, *, emit_json: bool = True) -> dict[str, str]:
    """Write the primary MSI score file and supporting tabular outputs."""

    paths = {
        "score": output_prefix,
        "distribution": f"{output_prefix}_dis_tab",
        "germline": f"{output_prefix}_germline",
        "somatic": f"{output_prefix}_somatic",
    }
    if emit_json:
        paths["summary_json"] = f"{output_prefix}_summary.json"
    for path in paths.values():
        _ensure_parent(path)

    with open(paths["score"], "w", encoding="utf-8", newline="\n") as handle:
        handle.write("normal_sample\ttumor_sample\ttotal_sites\tsomatic_sites\tgermline_sites\tmsi_score\tminimum_sites_met\n")
        handle.write(
            "\t".join(
                [
                    result.normal_sample,
                    result.tumor_sample,
                    str(result.total_sites),
                    str(result.somatic_sites),
                    str(result.germline_sites),
                    f"{result.score:.6f}",
                    "1" if result.minimum_sites_met else "0",
                ]
            )
            + "\n"
        )

    with open(paths["distribution"], "w", encoding="utf-8", newline="\n") as handle:
        handle.write(
            "chromosome\tlocation\trepeat_unit_bases\treference_repeat_times\tnormal_coverage\ttumor_coverage\tnormal_distribution\ttumor_distribution\tp_value\tq_value\tclassification\n"
        )
        for record in result.site_records:
            handle.write(
                "\t".join(
                    [
                        record.locus.chromosome,
                        str(record.locus.location),
                        record.locus.repeat_unit_bases,
                        str(record.locus.repeat_times),
                        str(record.normal_histogram.coverage),
                        str(record.tumor_histogram.coverage),
                        record.normal_histogram.distribution_string(),
                        record.tumor_histogram.distribution_string(),
                        f"{record.p_value:.8g}",
                        f"{record.q_value:.8g}",
                        record.classification,
                    ]
                )
                + "\n"
            )

    with open(paths["germline"], "w", encoding="utf-8", newline="\n") as handle:
        handle.write("chromosome\tlocation\trepeat_unit_bases\treference_repeat_times\tnormal_mode\ttumor_mode\tp_value\tq_value\n")
        for call in result.germline_calls:
            handle.write(
                "\t".join(
                    [
                        call.locus.chromosome,
                        str(call.locus.location),
                        call.locus.repeat_unit_bases,
                        str(call.locus.repeat_times),
                        "." if call.normal_mode is None else str(call.normal_mode),
                        "." if call.tumor_mode is None else str(call.tumor_mode),
                        f"{call.p_value:.8g}",
                        f"{call.q_value:.8g}",
                    ]
                )
                + "\n"
            )

    with open(paths["somatic"], "w", encoding="utf-8", newline="\n") as handle:
        handle.write("chromosome\tlocation\trepeat_unit_bases\treference_repeat_times\tnormal_mode\ttumor_mode\tp_value\tq_value\n")
        for call in result.somatic_calls:
            handle.write(
                "\t".join(
                    [
                        call.locus.chromosome,
                        str(call.locus.location),
                        call.locus.repeat_unit_bases,
                        str(call.locus.repeat_times),
                        "." if call.normal_mode is None else str(call.normal_mode),
                        "." if call.tumor_mode is None else str(call.tumor_mode),
                        f"{call.p_value:.8g}",
                        f"{call.q_value:.8g}",
                    ]
                )
                + "\n"
            )

    if emit_json:
        with open(paths["summary_json"], "w", encoding="utf-8", newline="\n") as handle:
            json.dump(
                {
                    "normal_sample": result.normal_sample,
                    "tumor_sample": result.tumor_sample,
                    "total_sites": result.total_sites,
                    "somatic_sites": result.somatic_sites,
                    "germline_sites": result.germline_sites,
                    "score": result.score,
                    "minimum_sites_met": result.minimum_sites_met,
                    "parameters": result.parameters,
                    "site_records": [
                        {
                            "chromosome": record.locus.chromosome,
                            "location": record.locus.location,
                            "repeat_unit_bases": record.locus.repeat_unit_bases,
                            "reference_repeat_times": record.locus.repeat_times,
                            "normal_histogram": record.normal_histogram.to_jsonable(),
                            "tumor_histogram": record.tumor_histogram.to_jsonable(),
                            "p_value": record.p_value,
                            "q_value": record.q_value,
                            "classification": record.classification,
                        }
                        for record in result.site_records
                    ],
                },
                handle,
                indent=2,
                sort_keys=True,
            )
            handle.write("\n")

    return paths
