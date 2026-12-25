/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.List;
import java.util.Map;
import org.jlinalg.singlecell.ScanpyMarkerFilter;
import org.jlinalg.singlecell.ScanpyWilcoxon;

import static org.jlinalg.cli.FollowupSupport.*;

final class ScanpyMarkerFilterCli {
    private ScanpyMarkerFilterCli() {}

    static ScanpyMarkerFilter parse(Map<String,String> opts, ScanpyWilcoxon.Scale scale,
            Map<String,Object> manifest, List<String> warnings) {
        String mode = opts.get("filter-markers");
        if (mode == null) {
            for (String k : List.of("min-in-group-fraction", "max-out-group-fraction", "min-fold-change",
                    "compare-abs", "max-p", "p-column"))
                if (opts.containsKey(k)) throw new IllegalArgumentException("Choose --filter-markers scanpy or cutoffs before --" + k);
            return null;
        }
        if (scale == ScanpyWilcoxon.Scale.AS_IS)
            throw new IllegalArgumentException("Use --scale log1p with marker filtering");
        boolean absolute = bool(opts, "compare-abs", false);
        if (mode.equals("scanpy")) {
            if (opts.containsKey("p-column") || opts.containsKey("max-p"))
                throw new IllegalArgumentException("Use --filter-markers cutoffs to filter p-values");
            double lower = number(opts, "min-in-group-fraction", 0.25);
            double upper = number(opts, "max-out-group-fraction", 0.5);
            double fold = number(opts, "min-fold-change", 1);
            manifest.put("marker_filter", Map.of("mode", mode, "min_in_group_fraction", lower,
                    "max_out_group_fraction", upper, "min_log2_fold_change", fold, "compare_abs", absolute,
                    "strict", true, "comparator", "rest"));
            warnings.add("Detection filtering compares each target to all other cells and applies no P cutoff.");
            return ScanpyMarkerFilter.detection(lower, upper, fold, absolute);
        }
        if (!mode.equals("cutoffs")) throw new IllegalArgumentException("Use --filter-markers scanpy or cutoffs");
        if (opts.containsKey("min-in-group-fraction") || opts.containsKey("max-out-group-fraction"))
            throw new IllegalArgumentException("Use --filter-markers scanpy for detection fractions");
        if (!opts.containsKey("max-p") || !opts.containsKey("min-fold-change"))
            throw new IllegalArgumentException("Specify --max-p and --min-fold-change for cutoffs");
        boolean adjusted = switch (required(opts, "p-column")) {
            case "raw" -> false;
            case "adjusted" -> true;
            default -> throw new IllegalArgumentException("Use --p-column adjusted or raw");
        };
        double p = number(opts, "max-p", 0);
        double fold = number(opts, "min-fold-change", 0);
        manifest.put("marker_filter", Map.of("mode", mode, "p_column", opts.get("p-column"),
                "max_p", p, "min_log2_fold_change", fold, "compare_abs", absolute,
                "strict", true, "comparator", "ranked"));
        if (!adjusted) warnings.add("Selection uses raw P values without multiple-testing adjustment.");
        return ScanpyMarkerFilter.cutoffs(fold, adjusted, p, absolute);
    }
}
