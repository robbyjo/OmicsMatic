/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Figure 3 uses direct posterior maxima, independently of connected components. */
final class ColocGroupHits {
    private record Key(String tissue, String gwas, String cluster, int index, String variant) {}
    private static final class Maxima {
        double e = -1, pc = -1;
        void add(boolean isE, double h4) {
            if (isE) e = Math.max(e,h4);
            else pc = Math.max(pc,h4);
        }
    }

    private final Map<Key,Maxima> sets = new LinkedHashMap<>();
    private final Map<Key,Maxima> variants = new LinkedHashMap<>();
    private final Map<Key,Maxima> studies = new LinkedHashMap<>();
    private final double cutoff;
    private final boolean inclusive;

    ColocGroupHits(double cutoff, boolean inclusive) {
        this.cutoff = cutoff;
        this.inclusive = inclusive;
    }

    boolean passes(double h4) {
        return inclusive ? h4 >= cutoff : h4 > cutoff;
    }

    void add(String tissue, String study, String cluster, int index, String hit, boolean isE, double h4) {
        sets.computeIfAbsent(new Key(tissue,study,cluster,index,"."),k -> new Maxima()).add(isE,h4);
        variants.computeIfAbsent(new Key(".",".",".",0,hit),k -> new Maxima()).add(isE,h4);
        studies.computeIfAbsent(new Key(".",study,".",0,hit),k -> new Maxima()).add(isE,h4);
    }

    void write(Path dir) throws IOException {
        try (var direct = output(dir,"direct.tsv","scope","tissue","gwas_id","cluster_id","gwas_cs_idx",
                     "gwas_hit","max_e_h4","max_pc_h4","category");
             var summary = output(dir,"summary.tsv","scope","total","e_only","both","pc_only","neither",
                     "missing_e","missing_pc")) {
            writeScope("tissue_cluster_cs",sets,direct,summary);
            writeScope("variant",variants,direct,summary);
            writeScope("gwas_variant",studies,direct,summary);
        }
    }

    private void writeScope(String scope, Map<Key,Maxima> values, VariantScoreAnalysis.TableWriter direct,
                            VariantScoreAnalysis.TableWriter summary) throws IOException {
        int eOnly = 0, pcOnly = 0, both = 0, neither = 0, missingE = 0, missingPc = 0;
        for (var entry : values.entrySet()) {
            Key k = entry.getKey();
            Maxima m = entry.getValue();
            boolean e = passes(m.e), pc = passes(m.pc);
            if (m.e < 0) missingE++;
            if (m.pc < 0) missingPc++;
            String category;
            if (e && pc) { category = "both"; both++; }
            else if (e) { category = "e_only"; eOnly++; }
            else if (pc) { category = "pc_only"; pcOnly++; }
            else { category = "neither"; neither++; }
            direct.printRecord(scope,k.tissue,k.gwas,k.cluster,k.index == 0 ? "." : k.index,k.variant,
                    m.e < 0 ? "NA" : m.e,m.pc < 0 ? "NA" : m.pc,category);
        }
        summary.printRecord(scope,values.size(),eOnly,both,pcOnly,neither,missingE,missingPc);
    }
}
