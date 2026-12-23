/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.StudyMrReplication.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Preserve both testing resolutions. Several fine discovery cells may share one replication estimate. */
final class StudyMrLinks {
    private StudyMrLinks() {}

    private record Pair(String outcome, String gene) {}
    private static final class Totals {
        int discovery, discoveryHits, replication, replicationHits, linked, opposite, withH4, passed;
        final Set<Pair> pairs = new HashSet<>();
        final Set<Key> broad = new HashSet<>();
        final Set<String> genes = new HashSet<>();
        void write(VariantScoreAnalysis.TableWriter table, String label) throws IOException {
            table.printRecord(label, discovery, discoveryHits, pairs.size(), replication, replicationHits,
                    linked, opposite, withH4, passed, broad.size(), genes.size());
        }
    }

    static void write(StudyMrReplication study, Path dir, Map<String,Object> meta, List<String> warnings)
            throws IOException {
        var summaries = new TreeMap<String,Totals>();
        var all = new Totals();
        var targets = new LinkedHashMap<Key,List<Key>>();
        try (var map = output(dir,"cells.tsv","fine","broad")) {
            for (var e : study.mapping.entrySet()) map.printRecord(e.getKey(),e.getValue());
        }
        for (var entry : study.fits.entrySet()) {
            var test = entry.getKey();
            Key key = test.key();
            if (key.outcome().equals("ALL")) throw new IOException("Use an outcome label other than the summary label ALL");
            var current = summaries.computeIfAbsent(key.outcome(), o -> new Totals());
            boolean hit = entry.getValue().q() < FDR;
            if (test.replication()) {
                current.replication++;
                all.replication++;
                if (hit) { current.replicationHits++; all.replicationHits++; }
            } else {
                current.discovery++;
                all.discovery++;
                if (hit) {
                    Key parent = new Key(key.outcome(),study.mapping.get(key.cell()),key.gene());
                    targets.computeIfAbsent(parent, k -> new ArrayList<>()).add(key);
                    Pair pair = new Pair(key.outcome(),key.gene());
                    current.pairs.add(pair);
                    all.pairs.add(pair);
                    current.discoveryHits++;
                    all.discoveryHits++;
                }
            }
        }
        if (study.fits.keySet().stream().anyMatch(t -> t.replication() && !targets.containsKey(t.key())))
            throw new IOException("A replication test has no discovery hit in its broad cell, gene and outcome. Check the map and test families");
        int parentMatches = 0;
        var consumed = new HashSet<Key>();
        try (var table = output(dir, "associations.tsv", "outcome","fine_cell","gene","discovery_nsnp","discovery_beta",
                "discovery_q","broad_cell","replication_nsnp","replication_beta","replication_q","replication_status",
                "direction","source_cell","cell_match","signals","max_signal","max_pph4","coloc_status");
             var log = output(dir, "signals.tsv", SIGNALS)) {
            for (var entry : targets.entrySet()) {
                Key parent = entry.getKey();
                Report rep = study.fits.get(new Test(true,parent));
                boolean replicated = rep != null && rep.q() < FDR;
                var totals = summaries.get(parent.outcome());
                for (Key child : entry.getValue()) {
                    Report first = study.fits.get(new Test(false,child));
                    String direction = rep == null ? "NA" : first.b() == 0 || rep.b() == 0 ? "ZERO"
                            : Math.signum(first.b()) == Math.signum(rep.b()) ? "SAME" : "OPPOSITE";
                    if (replicated) {
                        totals.linked++;
                        all.linked++;
                        if (direction.equals("OPPOSITE")) { totals.opposite++; all.opposite++; }
                    }
                    String status = replicated ? "MISSING" : "NOT_REACHED";
                    String match = "NA";
                    List<Signal> group = study.signals.getOrDefault(child, List.of());
                    Signal winner = null;
                    if (!group.isEmpty()) {
                        if (!replicated) throw new IOException("A posterior is attached to an association without significant replication");
                        String source = group.get(0).sourceCell();
                        if (source.equals(child.cell())) match = "EXACT";
                        else if (source.equals(parent.cell()) && entry.getValue().size() == 1) {
                            match = "UNIQUE_PARENT";
                            parentMatches++;
                        } else throw new IOException("Ambiguous or unmatched source_cell. Supply a fine-cell posterior for each association");
                        consumed.add(child);
                        for (Signal s : group) {
                            if (winner == null || s.probability().compareTo(winner.probability()) > 0) winner = s;
                            log.printRecord(child.outcome(), child.cell(), child.gene(), source, s.id(), s.probability());
                        }
                        totals.withH4++;
                        all.withH4++;
                        status = winner.probability().compareTo(H4) >= 0 ? "PASS" : "BELOW";
                        if (status.equals("PASS")) {
                            for (Totals t : List.of(totals,all)) {
                                t.passed++;
                                t.broad.add(parent);
                                t.genes.add(child.gene());
                            }
                        }
                    }
                    table.printRecord(child.outcome(),child.cell(),child.gene(),first.n(),first.b(),first.q(),parent.cell(),
                            rep == null ? "NA" : rep.n(),rep == null ? "NA" : rep.b(),rep == null ? "NA" : rep.q(),
                            rep == null ? "UNAVAILABLE" : replicated ? "REPLICATED" : "FDR_FAIL",
                            direction, winner == null ? "NA" : winner.sourceCell(),match,group.size(),
                            winner == null ? "NA" : winner.id(),winner == null ? "NA" : winner.probability(),status);
                }
            }
        }
        if (!consumed.equals(study.signals.keySet()))
            throw new IOException("Unmatched posterior keys. Match the exact discovery cell, outcome and gene");
        try (var summary = output(dir,"summary.tsv","outcome","discovery_tests","discovery_hits","discovery_gene_outcomes",
                "replication_tests","replication_hits","replicated_fine","opposite_direction","with_pph4",
                "passing_fine","passing_broad","passing_genes")) {
            for (var row : summaries.entrySet()) row.getValue().write(summary,row.getKey());
            all.write(summary,"ALL");
        }
        meta.put("discovery_hits",all.discoveryHits);
        meta.put("replicated_fine",all.linked);
        meta.put("passing_fine",all.passed);
        if (!study.reports.isEmpty()) {
            warnings.add("R053 DISCREPANCY. The article reports 21 combinations and 16 genes. S9 gives "
                    + all.passed + " fine rows, " + all.broad.size() + " broad keys and " + all.genes.size()
                    + " genes at PPH4 >= 0.8. Retain all rows. Confirm the authors' selection before interpreting the shortlist.");
            warnings.add("R053 reconstruction uses effect-only discovery orientation and aligned replication alleles. "
                    + "The provided tables cannot establish the exact original preprocessing. Check both stages against estimates.tsv.");
        }
        if (parentMatches > 0) warnings.add("UNIQUE_PARENT (" + parentMatches + "). Confirm each inferred match between source_cell and fine_cell in associations.tsv.");
        if (all.opposite > 0) warnings.add("OPPOSITE (" + all.opposite + "). Review allele alignment and cell definitions. The reported FDR rule does not require concordant directions.");
        if (all.withH4 < all.linked) warnings.add("MISSING PPH4 (" + (all.linked-all.withH4) + "). Supply posteriors for replicated fine cells. Missing values remain unclassified.");
        if (all.discoveryHits > 0 && all.replication < targets.size())
            warnings.add("UNAVAILABLE. Some discovery hits have no estimable replication result. Inspect associations.tsv and unestimated.tsv.");
        warnings.add("Use complete families of aligned, independent instruments. Check LD and harmonization separately. "
                + "Colocalization uses supplied posteriors. This command does not fit coloc models or establish causality.");
    }
}
