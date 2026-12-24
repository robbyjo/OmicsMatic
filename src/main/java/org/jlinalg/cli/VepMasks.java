/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.util.*;
import org.jlinalg.genetics.VepConsequences105;

/** Study-specific annotation categories on one selected protein-coding CSQ row. */
final class VepMasks {
    private VepMasks() {}
    record Call(String category, String evidence) {}
    static final Call NONE = new Call("","");
    static final List<String> SCORES = List.of("LoF","REVEL","CADD_PHRED","DS_AG","DS_AL","DS_DG","DS_DL");

    private static final Set<String> LOFTEE = Set.of("stop_gained","frameshift_variant",
            "splice_acceptor_variant","splice_donor_variant");
    private static final Set<String> ALTERING = Set.of("missense_variant","start_lost","stop_lost",
            "inframe_insertion","inframe_deletion");
    private static final BigDecimal REVEL = new BigDecimal("0.773"), CADD = new BigDecimal("28.1"),
            LOW = new BigDecimal("0.2"), HIGH = new BigDecimal("0.5");

    static Call classify(String mask, Map<String,String> fields) throws IOException {
        if (mask.equals("none")) return NONE;
        var terms = List.of(fields.get("Consequence").split("&",-1));
        for (String term : terms) VepConsequences105.consequence(term);
        boolean requiresLof = !Collections.disjoint(terms,LOFTEE);
        if (mask.equals("six-term")) {
            boolean included = requiresLof || terms.contains("stop_lost") || terms.contains("start_lost");
            return new Call(included ? "PLOF" : "OUTSIDE", "SIX_TERM_CONSEQUENCE");
        }

        String lof = fields.get("LoF");
        if (!Set.of("HC","LC","",".","NA").contains(lof))
            throw new IOException("Provide one LOFTEE HC, LC or missing call per selected transcript");
        BigDecimal revel = score(fields,"REVEL"), cadd = score(fields,"CADD_PHRED");
        BigDecimal max = null;
        int observed = 0;
        for (String key : SCORES.subList(3,7)) {
            var ds = score(fields,key);
            if (ds != null) {
                max = max==null ? ds : max.max(ds);
                observed++;
            }
        }
        if (lof.equals("HC")) return new Call("PLOF","LOFTEE_HC");
        if (lof.equals("LC")) return new Call("DAMAGING","LOFTEE_LC");
        if (requiresLof) return new Call("UNRESOLVED","MISSING_LOFTEE");

        boolean altering = !Collections.disjoint(terms,ALTERING);
        // P194 gates the score tests on listed consequences. P210 lists
        // the thresholds separately and restricts its residual class.
        boolean testScores = altering || mask.equals("p210");
        if (testScores && revel!=null && revel.compareTo(REVEL)>=0) return new Call("DAMAGING","REVEL");
        if (testScores && cadd!=null && cadd.compareTo(CADD)>=0) return new Call("DAMAGING","CADD_PHRED");
        // One high delta suffices, but ruling out a high delta requires all four.
        if (max!=null && max.compareTo(mask.equals("p194") ? LOW : HIGH)>=0)
            return new Call("DAMAGING","SPLICEAI");
        if (observed!=4) return new Call("UNRESOLVED","INCOMPLETE_SPLICEAI");
        if (testScores && cadd==null) return new Call("UNRESOLVED","MISSING_CADD");
        if (terms.contains("missense_variant") && revel==null) return new Call("UNRESOLVED","MISSING_REVEL");
        if (altering) return new Call("OTHER_MISSENSE","BELOW_DAMAGING_THRESHOLDS");
        if (terms.contains("synonymous_variant") && max.compareTo(LOW)<0)
            return new Call("SYNONYMOUS","SPLICEAI_BELOW_0.2");
        return new Call("OUTSIDE","NO_STUDY_CATEGORY");
    }

    private static BigDecimal score(Map<String,String> fields, String key) throws IOException {
        String s = fields.get(key);
        if (s.isEmpty() || s.equals(".") || s.equals("NA")) return null;
        try {
            if (s.length()>80 || !s.matches("[+-]?(?:[0-9]+(?:[.][0-9]*)?|[.][0-9]+)(?:[Ee][+-]?[0-9]+)?"))
                throw new NumberFormatException();
            BigDecimal x = new BigDecimal(s);
            if (x.signum()<0 || (!key.equals("CADD_PHRED") && x.compareTo(BigDecimal.ONE)>0))
                throw new NumberFormatException();
            return x;
        } catch (NumberFormatException ex) {
            throw new IOException("Invalid " + key + ". Supply one nonnegative score per selected annotation. REVEL and splice deltas must be at most 1");
        }
    }
}
