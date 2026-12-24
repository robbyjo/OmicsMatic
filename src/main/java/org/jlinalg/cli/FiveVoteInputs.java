/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.util.*;
import java.util.regex.Pattern;
import org.jlinalg.cli.GwasCatalogTables.Table;
import org.jlinalg.genetics.MissenseMask;
import org.jlinalg.genetics.MissenseMask.State;
import org.jlinalg.genetics.VepConsequences105;

/** One population, one reviewed coding transcript per allele and gene. */
final class FiveVoteInputs {
    private static final List<String> CALLS = List.of("SIFT_pred", "Polyphen2_HDIV_pred",
            "Polyphen2_HVAR_pred", "LRT_pred", "MutationTaster_pred");
    private static final Set<String> MISSING = Set.of("", "-", ".", "NA");
    private static final Pattern DNA = Pattern.compile("[ACGT]+");
    private static final Pattern ID = Pattern.compile("[^\\s,;|&]+");
    private static final Pattern COUNT = Pattern.compile("[1-9][0-9]*");
    private static final Map<String,String> SELECTED = Map.of("chrom", "CHROM", "pos", "POS",
            "ref", "REF", "alt", "ALT", "gene", "Gene", "transcript", "Feature", "consequence", "Consequence");

    static Table open(GwasCatalogTables data) throws IOException {
        var fields = new ArrayList<>(List.of("genome_build", "chrom", "pos", "ref", "alt",
                "gene", "transcript", "consequence", "aaf", "alt_count"));
        fields.addAll(CALLS);
        return data.open("input", fields.toArray(String[]::new));
    }

    static Table selected(GwasCatalogTables data) throws IOException {
        var fields = new ArrayList<>(SELECTED.values());
        fields.add("decision");
        return data.open("selected", fields.toArray(String[]::new));
    }

    private static void checkSelection(Table t, Table s) throws IOException {
        if (!s.next() || !s.field("decision").equals("SELECTED"))
            throw t.invalid("Missing SELECTED record in --selected. Match the input order");
        for (var pair : SELECTED.entrySet())
            if (!s.field(pair.getValue()).equals(t.field(pair.getKey())))
                throw t.invalid("Mismatched " + pair.getKey() + " in --selected. Check order, build and versions");
    }

    private final boolean sorted, binary, possible, zeroOnly;
    private final String build;
    private final Set<String> seenChrom = new HashSet<>();
    private final Map<String,String> geneChrom = new HashMap<>();
    private final Map<Allele,Observation> seen = new HashMap<>();
    private String lastChrom = "";
    private int lastPos;
    private record Allele(String chrom, int pos, String ref, String alt) {}
    private record Observation(BigDecimal aaf, Long count, Set<String> genes) {}
    record Row(String gene, BigDecimal aaf, Long count, State[] votes, MissenseMask mask, boolean compound) {}

    FiveVoteInputs(String build, boolean sorted, boolean binary, boolean possible, boolean zeroOnly) {
        this.build = build;
        this.sorted = sorted;
        this.binary = binary;
        this.possible = possible;
        this.zeroOnly = zeroOnly;
    }

    private State vote(Table t, int i) throws IOException {
        String name = CALLS.get(i), value = t.field(name);
        if (MISSING.contains(value)) return State.UNKNOWN;
        if (binary) return switch (value) {
            case "1" -> State.YES;
            case "0" -> State.NO;
            default -> throw t.invalid("Supply one binary 1, 0 or . for " + name);
        };
        if (value.equals("D")) return State.YES;
        if (i == 0 && value.equals("T")) return State.NO;
        if (i == 1 || i == 2) {
            if (value.equals("B")) return State.NO;
            if (value.equals("P")) return possible ? State.YES : State.NO;
        }
        if (i == 3 && value.equals("U")) return State.UNKNOWN;
        if (i == 3 && value.equals("N")) return State.NO;
        if (i == 4 && value.equals("A")) return State.YES;
        if (i == 4 && (value.equals("N") || value.equals("P"))) return State.NO;
        throw t.invalid("Invalid " + name + ". Supply one dbNSFP prediction for the selected transcript or .");
    }

    private static String id(Table t, String key) throws IOException {
        String value = t.id(key);
        if (MISSING.contains(value) || !ID.matcher(value).matches())
            throw t.invalid("Supply one unambiguous " + key);
        return value;
    }

    private static Long count(Table t) throws IOException {
        String raw = t.field("alt_count");
        if (MISSING.contains(raw)) return null;
        if (COUNT.matcher(raw).matches()) {
            try { return Long.valueOf(raw); }
            catch (NumberFormatException overflow) { throw t.invalid("alt_count exceeds 64-bit range"); }
        }
        throw t.invalid("Supply a positive integer alt_count or .");
    }

    private void register(Table t, Allele a, String gene, BigDecimal aaf, Long count) throws IOException {
        String chrom = geneChrom.putIfAbsent(gene, a.chrom);
        if (chrom != null && !chrom.equals(a.chrom))
            throw t.invalid("Gene on multiple chromosomes. Review gene IDs and pseudoautosomal loci");
        if (sorted) {
            if (!a.chrom.equals(lastChrom)) {
                if (!seenChrom.add(a.chrom)) throw t.invalid("Group each chromosome in one block");
                lastChrom = a.chrom;
                lastPos = 0;
            }
            if (a.pos < lastPos) throw t.invalid("Sort positions within each chromosome");
            if (a.pos != lastPos) seen.clear();
            lastPos = a.pos;
        }
        Observation obs = seen.computeIfAbsent(a, k -> new Observation(aaf, count, new HashSet<>()));
        if (!obs.genes.add(gene))
            throw t.invalid("Duplicate allele and gene. Resolve transcript ties before voting");
        if (!Objects.equals(obs.aaf, aaf) || !Objects.equals(obs.count, count))
            throw t.invalid("Inconsistent AAF or alternate count across genes at the same allele");
    }

    Row read(Table t, Table selected) throws IOException {
        return read(t, selected, null);
    }

    // Recheck the same identities, consequence vocabulary, counts and duplicates for saved numeric votes.
    Row read(Table t, Table selected, State[] saved) throws IOException {
        if (saved == null && !t.field("genome_build").equals(build)) throw t.invalid("Input build differs from --build");
        String chrom = GwasCatalogTables.chrom(t.id("chrom")), ref = t.id("ref"), alt = t.id("alt");
        int pos = GwasCatalogTables.pos(t.id("pos"));
        if (chrom == null || pos < 1 || ref.equals(alt) || !DNA.matcher(ref).matches() || !DNA.matcher(alt).matches())
            throw t.invalid("Check chromosome, positive position and distinct uppercase genomic ACGT alleles");
        String gene = id(t, "gene");
        id(t, "transcript");
        if (selected != null) checkSelection(t, selected);
        var terms = new HashSet<String>();
        for (String term : t.id("consequence").split("&", -1))
            if (!VepConsequences105.terms().containsKey(term) || !terms.add(term))
                throw t.invalid("Supply distinct Ensembl 105 consequence terms joined by &");
        BigDecimal aaf = null;
        if (!MISSING.contains(t.field("aaf"))) {
            aaf = GwasCatalogTables.fraction(t.field("aaf"));
            if (aaf == null || aaf.signum() == 0) throw t.invalid("Supply an observed AAF in (0,1] or .");
            aaf = aaf.stripTrailingZeros();
        }
        Long count = count(t);
        register(t, new Allele(chrom, pos, ref, alt), gene, aaf, count);
        State[] votes = saved;
        if (votes == null) {
            votes = new State[CALLS.size()];
            for (int i = 0; i < votes.length; i++) votes[i] = vote(t, i);
        }
        var mask = new MissenseMask(terms, zeroOnly, votes);
        return new Row(gene, aaf, count, votes, mask, !mask.missense() && terms.contains("missense_variant"));
    }
}
