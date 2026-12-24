/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.cli.GwasCatalogTables.Table;
import org.jlinalg.genetics.MissenseMask.*;
import org.yaml.snakeyaml.LoaderOptions;
import org.yaml.snakeyaml.Yaml;
import org.yaml.snakeyaml.constructor.SafeConstructor;

/** Verify the original voting transaction and independently reconstruct all mask decisions. */
final class RegenieFiveAudit {
    static final List<String> MASKS = Arrays.stream(Group.values()).map(g -> g.name().toLowerCase(Locale.ROOT)).toList();
    private static final List<String> VOTES = List.of("sift", "hdiv", "hvar", "lrt", "mutation_taster");
    private static final String[] ID = {"source_line", "chrom", "pos", "ref", "alt", "gene", "transcript"};
    private static final List<String> OUTPUTS = List.of("rows.tsv", "memberships.tsv", "counts.tsv",
            "WARNINGS.md", "analysis-status.json");
    private final Path root;
    private final Map<?,?> metadata;
    private final FiveVoteInputs parser;
    private final Profile profile;
    final List<String> bins;

    RegenieFiveAudit(Path root, String assembly, Map<Path,String> hashes,
                     Map<String,Object> manifest, List<String> warnings) throws IOException {
        this.root = root;
        Path meta = root.resolve("manifest.yaml");
        hashes.put(meta, AnalysisFileSupport.Pin.read(meta).sha256());
        if (Files.size(meta) > 4_194_304) throw new IOException("Oversized five-vote manifest");
        var options = new LoaderOptions();
        options.setAllowDuplicateKeys(false);
        Object data = new Yaml(new SafeConstructor(options)).load(Files.readString(meta));
        if (!(data instanceof Map<?,?> m) || !Integer.valueOf(1).equals(m.get("schema_version"))
                || !"missense-votes five".equals(m.get("operation")))
            throw new IOException("Supply the output directory of missense-votes five");
        metadata = m;
        if ("skipped".equals(m.get("analysis_status")))
            throw new VariantScoreAnalysis.Unavailable("The five-vote run skipped. Restore its inputs and rerun it");
        if (!"completed-with-warnings".equals(m.get("analysis_status"))
                || !(m.get("output_sha256") instanceof Map<?,?> files))
            throw new IOException("The supplied five-vote run was unsuccessful. Review its WARNINGS.md");
        for (String name : OUTPUTS) {
            Path file = root.resolve(name);
            var pin = AnalysisFileSupport.Pin.read(file);
            require(pin.sha256().equals(files.get(name)), "Hash mismatch for " + name);
            hashes.put(file, pin.sha256());
        }
        var status = RegenieRuntime.object(root.resolve("analysis-status.json"));
        require("completed-with-warnings".equals(status.get("status"))
                && status.get("exit_code") instanceof Number n && n.doubleValue() == 0, "Analysis status mismatch");
        require(assembly.equals(m.get("assembly")), "Assembly differs from --genome-build");
        String name = String.valueOf(m.get("profile"));
        profile = switch (name) {
            case "p127-regenie" -> Profile.P127_REGENIE;
            case "p127-meta" -> Profile.P127_META;
            case "p152-methods" -> Profile.P152_METHODS;
            case "p152-results" -> Profile.P152_RESULTS;
            default -> throw new IOException("Unknown five-vote profile");
        };
        boolean zero = "zero".equals(m.get("all_missense"));
        require((zero && name.startsWith("p127")) || "inclusive".equals(m.get("all_missense")),
                "Inconsistent all-missense policy");
        require("alt_count == 1".equals(m.get("singleton")), "Unknown singleton rule");
        parser = new FiveVoteInputs(assembly, "position".equals(m.get("order")), true, false, zero);
        bins = new ArrayList<>();
        for (int i = 0; i < profile.bins(); i++) bins.add(profile.label(i));
        for (String key : List.of("assembly", "profile", "all_missense", "calls", "polyphen",
                "selection_checked", "input_sha256", "singleton", "annotation_rows"))
            manifest.put("five_" + key, m.get(key));
        warnings.add("FIXED MEMBERSHIP. Review the source WARNINGS.md for " + name
                + " and confirm the stratum, transcript and prediction rules. "
                + "Study AAF and singleton status determine membership. Observed AC and AAF in sites.tsv "
                + "describe the analysis sample. No frequency re-binning or singleton carry was applied.");
    }

    private static void require(boolean valid, String why) throws IOException {
        if (!valid) throw new IOException(why + ". Restore or regenerate the complete missense-votes five output");
    }

    private static void check(Table row, String field, Object value) throws IOException {
        if (!value.toString().equals(row.field(field))) throw row.invalid("Inconsistent " + field
                + ". Rebuild the five-vote tables from reviewed calls");
    }

    @FunctionalInterface
    interface Consumer {
        void accept(Table t, String category, long bits) throws IOException;
    }

    void replay(List<String> masks, List<String> selectedBins, Consumer consumer) throws IOException {
        int n = 0;
        long yes = 0, unknown = 0;
        var totals = new TreeMap<String,int[][]>();
        var columns = new ArrayList<>(List.of(ID));
        columns.addAll(VOTES);
        columns.addAll(List.of("consequence", "aaf", "alt_count", "min_positive",
                "max_positive", "class", "zero", "five", "any", "all"));
        var membershipFields = new ArrayList<>(List.of(ID));
        membershipFields.addAll(MASKS);
        membershipFields.addAll(List.of("eligible", "bin"));
        var groups = Group.values();
        try (var row = new Table(root.resolve("rows.tsv"), columns.toArray(String[]::new));
             var cells = new Table(root.resolve("memberships.tsv"), membershipFields.toArray(String[]::new))) {
            while (row.next()) {
                check(row, "source_line", row.line);
                State[] votes = new State[5];
                for (int i = 0; i < votes.length; i++)
                    votes[i] = switch (row.field(VOTES.get(i))) {
                        case "1" -> State.YES;
                        case "0" -> State.NO;
                        case "NA" -> State.UNKNOWN;
                        default -> throw row.invalid("Invalid numeric vote in " + VOTES.get(i));
                    };
                var record = parser.read(row, null, votes);
                var mask = record.mask();
                check(row, "min_positive", mask.missense() ? mask.minPositive() : "NA");
                check(row, "max_positive", mask.missense() ? mask.maxPositive() : "NA");
                check(row, "class", mask.classification());
                check(row, "zero", mask.zero().code());
                for (Group group : List.of(Group.FIVE, Group.ANY, Group.ALL))
                    check(row, MASKS.get(group.ordinal()), mask.member(group).code());
                int[][] counts = totals.computeIfAbsent(record.gene(), k -> new int[bins.size()*groups.length][2]);
                long bits = 0;
                for (int i = 0; i < bins.size(); i++) {
                    if (!cells.next()) throw row.invalid("Missing membership rows. Regenerate the voting run");
                    for (String id : ID) check(cells, id, row.field(id));
                    String bin = bins.get(i);
                    check(cells, "bin", bin);
                    State eligible = profile.eligible(i, record.aaf(), record.count());
                    check(cells, "eligible", eligible.code());
                    int b = selectedBins.indexOf(bin);
                    for (Group group : groups) {
                        int index = i*groups.length + group.ordinal();
                        String name = MASKS.get(group.ordinal());
                        State value = eligible.and(mask.member(group));
                        check(cells, name, value.code());
                        if (value == State.YES) { counts[index][0]++; yes++; }
                        if (value == State.UNKNOWN) { counts[index][1]++; unknown++; }
                        int m = masks.indexOf(name);
                        if (b < 0 || m < 0) continue;
                        if (value == State.UNKNOWN)
                            throw row.invalid("Unresolved " + name + " in " + bin
                                    + ". Restore missing calls, AAF or alternate counts and rerun missense-votes five");
                        // The burden engine iterates masks first, then bins.
                        if (value == State.YES) bits |= 1L << (m*selectedBins.size() + b);
                    }
                }
                n++;
                consumer.accept(row, mask.classification().name(), bits);
            }
            require(!cells.next(), "Unexpected additional membership rows");
        }
        require(n > 0 && Integer.valueOf(n).equals(metadata.get("annotation_rows"))
                && Integer.valueOf(totals.size()).equals(metadata.get("genes"))
                && Long.toString(yes).equals(String.valueOf(metadata.get("definite_memberships")))
                && Long.toString(unknown).equals(String.valueOf(metadata.get("unresolved_memberships"))),
                "Vote totals disagree with the manifest");
        try (var table = new Table(root.resolve("counts.tsv"), "gene", "bin", "mask",
                "min_variants", "max_variants", "unresolved")) {
            for (var gene : totals.entrySet()) {
                int i = 0;
                for (String bin : bins) for (String mask : MASKS) {
                    require(table.next(), "Missing gene totals");
                    int[] pair = gene.getValue()[i++];
                    check(table, "gene", gene.getKey());
                    check(table, "bin", bin);
                    check(table, "mask", mask);
                    check(table, "min_variants", pair[0]);
                    check(table, "max_variants", pair[0] + pair[1]);
                    check(table, "unresolved", pair[1]);
                }
            }
            require(!table.next(), "Unexpected additional gene totals");
        }
    }
}
