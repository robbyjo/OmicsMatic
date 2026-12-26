/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.regex.Pattern;

/** Explicit input contracts shared by a full fit, refits and frequency maps. */
record MetalInputMode(boolean signedZ, boolean forward) {
    private static final String Z_HEADER = "MARKER\tALLELE1\tALLELE2\tZ\tN\tFREQ\tSTRAND";
    private static final Pattern DNA = Pattern.compile("[ACGTacgt]{1,10000}");

    static MetalInputMode of(Map<String,String> opts, boolean stderr) throws IOException {
        boolean z = opts.containsKey("statistic"), forward = opts.containsKey("alleles");
        if (z && (stderr || !"z".equals(opts.get("statistic"))))
            throw new IOException("Use --statistic z with --scheme samplesize only");
        if (forward && !"forward".equals(opts.get("alleles")))
            throw new IOException("Use --alleles forward for normalized forward-strand DNA");
        return new MetalInputMode(z,forward);
    }

    String header() { return signedZ ? Z_HEADER : MetalNative.INPUT; }

    void describe(Map<String,Object> manifest, List<String> warnings) {
        if (signedZ) {
            manifest.put("input_statistic","signed_z");
            warnings.add("Signed Z must refer to ALLELE1. Verify the supplied sample sizes or case and control counts for every marker.");
        }
        if (forward) {
            manifest.put("allele_mode","forward");
            warnings.add("Using literal forward alleles. Verify the same reference build, left alignment and normalization across all studies and frequency maps. No strand inference is performed.");
        }
    }

    MetalNative.Orientation orientation(String first, String second, String strand) throws IOException {
        if (!forward) return MetalNative.orientation(first,second,strand);
        if (!strand.equals("+")) throw new IOException("--alleles forward requires STRAND=+");
        if (!DNA.matcher(first).matches() || !DNA.matcher(second).matches())
            throw new IOException("Supply two forward DNA alleles of 1 to 10000 A/C/G/T bases each");
        String a = first.toLowerCase(Locale.ROOT), b = second.toLowerCase(Locale.ROOT);
        int order = a.compareTo(b);
        if (order==0) throw new IOException("Identical alleles");
        // A delimiter preserves the boundary between e.g. A/CG and AC/G.
        return new MetalNative.Orientation(order>0 ? b+"/"+a : a+"/"+b,false,order>0);
    }

    static String allele(String pair, boolean complement, int index) {
        if (pair.isEmpty()) return MetalPooling.NA;
        int split = pair.indexOf('/');
        if (split>=0) return index==0 ? pair.substring(0,split) : pair.substring(split+1);
        char base = pair.charAt(index);
        return String.valueOf(complement ? MetalPooling.other(base) : base);
    }

    static boolean palindromic(String pair) {
        // Only a two-base legacy key or two single bases separated by '/'.
        return pair.length()<=3 && MetalPooling.other(pair.charAt(0))==pair.charAt(pair.length()-1);
    }
}
