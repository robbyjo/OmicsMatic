/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** P183 Fig. 3C–E. Method support, gene identities and trait-specific loci are different counting units. */
final class StudyBrainCounts {
    private record Key(String trait, String locus) {}
    private record Association(Key key, String gene) {}
    private static final int PCG = 0, LNC = 1, OTHER = 2;
    private static final int[] S4_ORDER = {0, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 1, 12, 13, 14};

    private static int category(String type) throws IOException {
        return switch (type) {
            case "PCG" -> PCG;
            case "lncRNA_GENCODE", "lncRNA_Novel" -> LNC;
            case "others" -> OTHER;
            default -> throw new IOException("Unexpected P183 transcript category " + type);
        };
    }

    private static final class Signal {
        final String lead;
        final int[] counts = new int[3], evidence = new int[3];
        int rows, mhcRows;
        boolean inS4;

        Signal(String lead) { this.lead = lead; }

        void add(int group, boolean mhc, boolean supported) {
            rows++;
            if (mhc) {
                mhcRows++;
            } else {
                counts[group]++;
                if (supported) evidence[group]++;
            }
        }
    }

    private static final class Genes {
        final Set<String> lncrna = new HashSet<>(), novel = new HashSet<>(), pcg = new HashSet<>();
        final Set<String> loci = new HashSet<>();

        void add(int group, String id, String type, String locus) {
            if (group == OTHER) return;
            if (group == PCG) pcg.add(id);
            else lncrna.add(id);
            if (type.equals("lncRNA_Novel")) novel.add(id);
            if (!locus.equals("NA")) loci.add(locus);
        }
    }

    private final Map<Key, Signal> signals = new LinkedHashMap<>();
    private final Set<String> traits = new HashSet<>();
    private final Map<Association, Integer> rowByGene = new HashMap<>();
    private final Genes all = new Genes(), scz = new Genes(), filtered = new Genes(), filteredScz = new Genes();
    private int missing, mhcRows, discordant, otherRows, scoreChanges, changedLinks, twasOnly;

    void run(List<String[]> s4, List<String[]> s5, List<String[]> s6, Path dir, List<String> warnings)
            throws IOException {
        priorities(s5, dir);
        crosswalk(s4, s5, dir);
        try (var out = output(dir, "summary.tsv", "metric", "observed", "reported", "status")) {
            var summary = new Summary(out, warnings);
            summary.note("s4_rows", s4.size());
            summary.note("s4_changed_rows", changedLinks);
            summary.note("s4_twas_only", twasOnly);
            summary.note("s5_rows", s5.size());
            summary.note("s5_missing_locus", missing);
            summary.note("s5_mhc_rows", mhcRows);
            summary.note("s5_other_rows", otherRows);
            summary.note("s5_trait_labels", traits.size());
            summary.note("s5_score_mismatches", scoreChanges);
            summary.note("s5_mhc_discordance", discordant);
            summary.genes(filtered, filteredScz, false);
            summary.genes(all, scz, true);
            summarizeSignals(dir, summary);
            summary.note("s6_rows", s6.size());
            summary.compare("s6_probes", s6.stream().map(row -> row[1]).distinct().count(), 8);
        }
        warnings.add("Keep the raw S5 trait labels (" + traits.size() + " spellings for 14 traits). "
                + "Check neuroticism/Neuroticism and SmokingInitiation/SmkInt before grouping. "
                + "Use GeneID rather than gene symbols. The " + otherRows + " rows labelled others remain separate.");
        warnings.add("Use the source Is_in_MHC flag for primary counts. It disagrees with the index position "
                + "on " + discordant + " rows. Check the feature and locus definitions before interpreting the "
                + "with_mhc sensitivity counts. " + missing + " rows have no GWAS locus and contribute only to gene counts.");
        warnings.add("The five S5 columns count reported support, including each OPERA column separately. "
                + "NA can mean untested or unavailable. Obtain the full tests, denominators and heterogeneity "
                + "results before interpreting selection. TWAS alone does not establish colocalization.");
        warnings.add("S4 lists published signals. " + twasOnly + " individual rows have only TWAS support and "
                + changedLinks + " differ in printed precision from S5. Inspect s4-links.tsv and keep both source tables.");
        warnings.add("The S5 evidence counts omit separate PCG splicing and circular RNA matches. "
                + "S6 has no COLOC PP4 or GWAS_Locus field. Obtain complete clumps and pairwise tests "
                + "before claiming the Figure 3E partition or validating both circRNA methods.");
    }

    private void priorities(List<String[]> s5, Path dir) throws IOException {
        try (var out = output(dir, "priorities.tsv", "source_row", "trait", "gene", "type", "mhc", "smr",
                "coloc", "twas", "opera_1x", "opera_2x", "votes", "reported_score", "prioritized", "signal_evidence")) {
            int number = 2;
            for (String[] r : s5) {
                number++;
                var key = new Key(r[0], r[11]);
                var gene = new Association(key, r[7]);
                if (rowByGene.put(gene, number) != null)
                    throw new IOException("Ambiguous S5 association at row " + number);
                traits.add(key.trait());
                int group = category(r[8]);
                if (group == OTHER) otherRows++;
                boolean mhc = r[10].equals("1");
                if (mhc) mhcRows++;
                boolean smr = !r[1].equals("NA"), coloc = !r[2].equals("NA"), twas = !r[3].equals("NA");
                boolean one = !r[4].equals("NA"), two = !r[5].equals("NA");
                int votes = 0;
                for (int i = 1; i <= 5; i++) if (!r[i].equals("NA")) votes++;
                int reported = Integer.parseInt(r[6]);
                if (votes != reported) scoreChanges++;
                boolean support = smr || coloc || one || two;
                out.printRecord(number, key.trait(), gene.gene(), r[8], r[10], smr, coloc, twas, one, two,
                        votes, reported, reported >= 2, support);

                if (reported >= 2) {
                    all.add(group, gene.gene(), r[8], key.locus());
                    if (!mhc) filtered.add(group, gene.gene(), r[8], key.locus());
                    if (key.trait().equals("SCZ")) {
                        scz.add(group, gene.gene(), r[8], key.locus());
                        if (!mhc) filteredScz.add(group, gene.gene(), r[8], key.locus());
                    }
                }
                if (key.locus().equals("NA")) {
                    missing++;
                    continue;
                }
                if (mhc != inMhc(key.locus())) discordant++;
                var signal = signals.computeIfAbsent(key, unused -> new Signal(r[12]));
                if (!signal.lead.equals(r[12])) throw new IOException("Conflicting S5 leads at row " + number);
                signal.add(group, mhc, support);
            }
        }
    }

    private static boolean inMhc(String locus) {
        if (!locus.startsWith("chr6:")) return false;
        int position = Integer.parseInt(locus.substring(5));
        return position >= 25_000_000 && position <= 34_000_000;
    }

    private void crosswalk(List<String[]> s4, List<String[]> s5, Path dir) throws IOException {
        try (var out = output(dir, "s4-links.tsv", "s4_row", "s5_row", "changed_fields")) {
            int row = 2;
            for (String[] r : s4) {
                row++;
                var key = new Key(r[0], r[1]);
                Integer match = rowByGene.get(new Association(key, r[8]));
                Signal signal = signals.get(key);
                if (match == null || signal == null)
                    throw new IOException("Check the P183 workbook. No matching S5 association for S4 row " + row);
                signal.inS4 = true;
                if (!r[4].equals("NA") && r[7].equals("1")) twasOnly++;
                var s = s5.get(match - 3);
                var changed = new ArrayList<String>();
                for (int i = 0; i < s.length; i++) {
                    String field = r[S4_ORDER[i]];
                    if (field.equals(s[i])) continue;
                    // The crosswalk permits only numerical print differences on the two -log10(P) scales.
                    if ((i != 1 && i != 3) || field.equals("NA") || s[i].equals("NA")
                            || Math.abs(Double.parseDouble(field) - Double.parseDouble(s[i])) > 5e-9)
                        throw new IOException("Unexpected S4 versus S5 difference at S4 row " + row);
                    changed.add(i == 1 ? "SMR" : "TWAS");
                }
                if (!changed.isEmpty()) changedLinks++;
                out.printRecord(row, match, changed.isEmpty() ? "NONE" : String.join(",", changed));
            }
        }
    }

    private void summarizeSignals(Path dir, Summary summary) throws IOException {
        var allLoci = new HashSet<String>();
        var loci = new HashSet<String>();
        var s4Loci = new HashSet<String>();
        int retained = 0, s4Keys = 0, pcg = 0, lnc = 0, union = 0;
        try (var out = output(dir, "signals.tsv", "trait", "locus", "lead", "in_s4", "rows", "mhc_rows",
                "pcg", "lncrna", "others", "pcg_evidence", "lncrna_evidence", "others_evidence")) {
            for (var entry : signals.entrySet()) {
                Key key = entry.getKey();
                Signal s = entry.getValue();
                out.printRecord(key.trait(), key.locus(), s.lead, s.inS4, s.rows, s.mhcRows, s.counts[PCG],
                        s.counts[LNC], s.counts[OTHER], s.evidence[PCG], s.evidence[LNC], s.evidence[OTHER]);
                allLoci.add(key.locus());
                if (s.inS4) {
                    s4Loci.add(key.locus());
                    s4Keys++;
                }
                // A single clump can include both MHC-flagged and unflagged features.
                if (s.rows == s.mhcRows) continue;
                retained++;
                loci.add(key.locus());
                if (s.evidence[PCG] > 0) pcg++;
                if (s.evidence[LNC] > 0) lnc++;
                if (s.evidence[PCG] > 0 || s.evidence[LNC] > 0) union++;
            }
        }
        summary.compare("s4_trait_loci", s4Keys, 72);
        summary.note("s4_loci", s4Loci.size());
        summary.compare("s5_trait_loci", retained, 1038);
        summary.note("s5_loci", loci.size());
        summary.note("s5_trait_loci_with_mhc", signals.size());
        summary.note("s5_loci_with_mhc", allLoci.size());
        summary.note("s5_pcg_evidence", pcg);
        summary.note("s5_lncrna_evidence", lnc);
        summary.note("s5_evidence_union", union);
        summary.note("s5_lncrna_without_pcg", union - pcg);
    }

    private record Summary(VariantScoreAnalysis.TableWriter out, List<String> warnings) {
        void note(String metric, long value) throws IOException {
            out.printRecord(metric, value, "NA", "DESCRIPTIVE");
        }

        void compare(String metric, long value, int reported) throws IOException {
            out.printRecord(metric, value, reported, value == reported ? "MATCH" : "DIFFERENT");
            if (value != reported)
                warnings.add("P183 " + metric + " counted " + value + " versus " + reported
                        + " reported. Check the MHC sensitivity in summary.tsv and the original roster.");
        }

        void genes(Genes genes, Genes schizophrenia, boolean includeMhc) throws IOException {
            gene("lncrna", genes.lncrna.size(), 795, includeMhc);
            gene("novel", genes.novel.size(), 402, includeMhc);
            gene("pcg", genes.pcg.size(), 678, includeMhc);
            gene("scz_lncrna", schizophrenia.lncrna.size(), 176, includeMhc);
            gene("scz_novel", schizophrenia.novel.size(), 81, includeMhc);
            gene("scz_pcg", schizophrenia.pcg.size(), 173, includeMhc);
            gene("scz_loci", schizophrenia.loci.size(), 104, includeMhc);
        }

        private void gene(String metric, int count, int reported, boolean includeMhc) throws IOException {
            if (includeMhc) note(metric + "_with_mhc", count);
            else compare(metric, count, reported);
        }
    }
}
