/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.required;

/** Select one recorded numeric bin for variance tests, retaining the burden matrix's stride. */
record RegenieFiveCutoff(RegenieMasks.Bin bin, int index, int stride) {
    static void prepare(Map<String,String> o) throws IOException {
        boolean single = "vc-java".equals(o.get("method"));
        if (single || "rgc-java".equals(o.get("method"))) {
            if (o.containsKey("vc-max-aaf"))
                throw new IOException("Replace --vc-max-aaf with an exact --five-vc-bin from counts.tsv");
            if (single && o.containsKey("five-bins"))
                throw new IOException("For vc-java select one --five-vc-bin and omit --five-bins");
            required(o, "five-vc-bin");
        } else if (o.containsKey("five-vc-bin")) {
            throw new IOException("--five-vc-bin requires vc-java or rgc-java");
        }
    }

    static List<String> select(Map<String,String> o, List<String> bins) throws IOException {
        if (!o.containsKey("five-vc-bin")) return bins;
        String label = required(o, "five-vc-bin");
        if (label.equals("SINGLETON") || !bins.contains(label))
            throw new IOException("Select one numeric --five-vc-bin from " + bins
                    + " using its exact LT_ or LE_ label. Include it in any --five-bins selection");
        if ("vc-java".equals(o.get("method"))) return List.of(label);
        if (o.containsKey("five-bins")) return bins;
        // Source profiles store broadest first. Joint testing normally starts with singletons.
        var ordered = new ArrayList<>(bins);
        Collections.reverse(ordered);
        return List.copyOf(ordered);
    }

    static RegenieFiveCutoff of(RegenieMasks masks, Map<String,String> o) throws IOException {
        String label = required(o, "five-vc-bin");
        var bins = masks.bins();
        for (int i = 0; i < bins.size(); i++)
            if (bins.get(i).label().equals(label)) return new RegenieFiveCutoff(bins.get(i), i, bins.size());
        throw new IOException("Missing variance bin in the selected five-vote masks");
    }

    boolean includes(RegenieMasks.Site site, int maskIndex) {
        return (site.fixed() & (1L << (maskIndex * stride + index))) != 0;
    }
}
