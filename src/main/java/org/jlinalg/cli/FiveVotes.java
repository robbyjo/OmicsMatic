/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.MissenseMask.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Human UKB study mask definitions on supplied calls, before any association testing. */
final class FiveVotes {
    static final String HELP = """
            missense-votes five --input TSV --build GRCh37|GRCh38 --out NEW --calls binary|dbnsfp
                --profile p127-regenie|p127-meta|p152-methods|p152-results
                Require --p127-all zero|inclusive for P127 and --polyphen d|dp for dbnsfp.
                Optional --selected selected.tsv from vep-tools --select, in the same order.
                Optional --order position for chromosome blocks sorted by position, default any.
                genome_build chrom pos ref alt gene transcript consequence SIFT_pred
                Polyphen2_HDIV_pred Polyphen2_HVAR_pred LRT_pred MutationTaster_pred aaf alt_count
            Supply one coding transcript per allele and gene. Use fractions for alternate frequencies.
            NA indicates unresolved membership. Check WARNINGS.md and docs/literature/missense-five.md.
            """;
    static final Set<String> FLAGS = Set.of("profile", "calls", "polyphen", "p127-all", "selected", "order");
    private static final Group[] GROUPS = Group.values();

    private FiveVotes() {}

    private static String choice(Map<String,String> o, String name, String... values) throws IOException {
        String value = o.get(name);
        for (String v : values) if (v.equals(value)) return v;
        throw new IOException("Specify --" + name + " " + String.join("|", values));
    }

    private static final class Totals {
        final int[][] yes, unknown;
        Totals(int bins) {
            yes = new int[bins][GROUPS.length];
            unknown = new int[bins][GROUPS.length];
        }
        void write(VariantScoreAnalysis.TableWriter counts, String gene, Profile profile) throws IOException {
            for (int i = 0; i < yes.length; i++) {
                for (Group group : GROUPS) {
                    int j = group.ordinal();
                    counts.printRecord(gene, profile.label(i), group.name().toLowerCase(Locale.ROOT),
                            yes[i][j], yes[i][j] + unknown[i][j], unknown[i][j]);
                }
            }
        }
    }

    static int run(GwasCatalogTables data, Path dir, String build, Map<String,String> o,
                   Map<String,Object> manifest, List<String> warnings) throws IOException {
        String name = choice(o, "profile", "p127-regenie", "p127-meta", "p152-methods", "p152-results");
        Profile profile = Profile.valueOf(name.toUpperCase(Locale.ROOT).replace('-', '_'));
        boolean p127 = name.startsWith("p127");
        if (!p127 && o.containsKey("p127-all")) throw new IOException("Remove --p127-all for P152");
        String all = p127 ? choice(o, "p127-all", "zero", "inclusive") : "inclusive";
        String calls = choice(o, "calls", "binary", "dbnsfp");
        boolean binary = calls.equals("binary");
        if (binary && o.containsKey("polyphen")) throw new IOException("Remove --polyphen for binary calls");
        String poly = binary ? "preclassified" : choice(o, "polyphen", "d", "dp");
        String order = o.containsKey("order") ? choice(o, "order", "any", "position") : "any";
        var parser = new FiveVoteInputs(build, order.equals("position"), binary, poly.equals("dp"), all.equals("zero"));
        manifest.put("profile", name);
        manifest.put("all_missense", all);
        manifest.put("calls", calls);
        manifest.put("polyphen", poly);
        manifest.put("order", order);
        manifest.put("singleton", "alt_count == 1");
        manifest.put("selection_checked", o.containsKey("selected"));
        warnings.add(p127
                ? "P127. Review --p127-all " + all + " against the zero-vote wording. "
                + "Use the 1% bin alone for the paper's SKATO-ACAT and ACATV-ACAT."
                : "P152. Results and Methods use different frequency bins. Check --profile " + name
                + ". Uses six Methods loss terms. Supplementary Table 6 assigns start/stop loss and UTR splice terms differently.");
        warnings.add("SUPPLIED CALLS. Verify the canonical coding transcript and release, prediction rules, "
                + "population-specific alternate frequencies and singleton counts. No model or association test ran.");
        if (!o.containsKey("selected"))
            warnings.add("UNCHECKED SELECTION. Supply matching --selected from vep-tools for an identity and order check.");
        Map<String,Totals> genes = new TreeMap<>();
        int n = 0, compound = 0, partial = 0, missingFrequency = 0, missingCount = 0;
        long unresolved = 0, included = 0;
        try (var t = FiveVoteInputs.open(data);
             var selected = o.containsKey("selected") ? FiveVoteInputs.selected(data) : null;
             var rows = output(dir, "rows.tsv", "source_line", "chrom", "pos", "ref", "alt", "gene", "transcript",
                     "consequence", "aaf", "alt_count", "sift", "hdiv", "hvar", "lrt", "mutation_taster",
                     "min_positive", "max_positive", "class", "zero", "five", "any", "all");
             var memberships = output(dir, "memberships.tsv", "source_line", "chrom", "pos", "ref", "alt",
                     "gene", "transcript", "bin", "eligible", "plof", "five", "any", "all",
                     "plof_five", "plof_any", "plof_all");
             var counts = output(dir, "counts.tsv", "gene", "bin", "mask", "min_variants", "max_variants", "unresolved")) {
            while (t.next()) {
                var row = parser.read(t, selected);
                var mask = row.mask();
                var v = row.votes();
                var totals = genes.computeIfAbsent(row.gene(), k -> new Totals(profile.bins()));
                n++;
                if (row.compound()) compound++;
                if (row.aaf() == null) missingFrequency++;
                if (row.count() == null) missingCount++;
                if (mask.minPositive() != mask.maxPositive()) partial++;
                rows.printRecord(t.line, t.field("chrom"), t.field("pos"), t.field("ref"), t.field("alt"),
                        row.gene(), t.field("transcript"), t.field("consequence"), t.field("aaf"), t.field("alt_count"),
                        v[0].code(), v[1].code(), v[2].code(), v[3].code(), v[4].code(),
                        mask.missense() ? mask.minPositive() : "NA", mask.missense() ? mask.maxPositive() : "NA",
                        mask.classification(), mask.zero().code(), mask.member(Group.FIVE).code(),
                        mask.member(Group.ANY).code(), mask.member(Group.ALL).code());
                Object[] fields = {t.line, t.field("chrom"), t.field("pos"), t.field("ref"), t.field("alt"),
                        row.gene(), t.field("transcript"), null, null, null, null, null, null, null, null, null};
                for (int i = 0; i < profile.bins(); i++) {
                    State eligible = profile.eligible(i, row.aaf(), row.count());
                    fields[7] = profile.label(i);
                    fields[8] = eligible.code();
                    for (Group group : GROUPS) {
                        State member = eligible.and(mask.member(group));
                        int j = group.ordinal();
                        fields[9 + j] = member.code();
                        if (member == State.YES) {
                            totals.yes[i][j]++;
                            included++;
                        } else if (member == State.UNKNOWN) {
                            totals.unknown[i][j]++;
                            unresolved++;
                        }
                    }
                    memberships.printRecord(fields);
                }
            }
            if (selected != null && selected.next()) throw selected.invalid("Extra rows in --selected. Match input exactly");
            for (var e : genes.entrySet()) e.getValue().write(counts, e.getKey(), profile);
        }
        manifest.put("genes", genes.size());
        manifest.put("incomplete_missense", partial);
        manifest.put("missing_aaf", missingFrequency);
        manifest.put("missing_alt_count", missingCount);
        manifest.put("compound_loss_missense", compound);
        manifest.put("unresolved_memberships", unresolved);
        manifest.put("definite_memberships", included);
        if (compound > 0) warnings.add("COMPOUND. Reviewed as pLoF only on " + compound
                + " rows with both loss and missense terms. Confirm consequence priorities.");
        if (partial + (long) missingFrequency + missingCount > 0)
            warnings.add("MISSING EVIDENCE. Incomplete missense calls on " + partial + " rows, missing AAF on "
                    + missingFrequency + ", missing count on " + missingCount + ". Restore these inputs. Review "
                    + unresolved + " unresolved mask cells. Never count NA as a negative vote.");
        if (included == 0) warnings.add("NO DEFINITE MEMBERSHIPS. Check frequencies, labels and group criteria before testing.");
        return n;
    }
}
