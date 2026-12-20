/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import org.apache.commons.csv.*;

/** P127. Select conditioning variants from supplied within-effect probabilities. */
final class SusieConditionList {
    private SusieConditionList() {}

    static final String HELP = """
            susie-tools condition-list --input TABLE.tsv[.gz] --format conditional|worker|effects --out NEW
              conditional: set_id, variant_id, conditional_pip. Supply a unique set ID across all loci.
              worker: worker/credible-sets.tsv from a verified susie-tools model.
              effects: native susie effects TSV, selecting only in_credible_set=true rows.
              Rank members by within-set posterior (alpha), never marginal PIP. Exact ties fail by
              default. Pass --ties first to select the first input member tied for the maximum.
              Check leads.tsv before using condition-list.txt. Check build, alleles, variant IDs,
              source fit admission and completeness yourself. This command does no fitting or conditioning.
              SKIP3 restore the missing file. FAIL2 resolve the reported input error. Retry in NEW output.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 && Set.of("--help","-h").contains(args[0])) { out.print(HELP); return 0; }
        try {
            var flags = Arrays.stream(args).filter(a -> !a.equals("--no-config") && !a.equals("--no-log"))
                    .toArray(String[]::new);
            var opts = FollowupSupport.options(flags,Set.of("input","format","ties","out"));
            return VariantScoreAnalysis.execute("susie-tools","condition-list",opts,out,err,
                    (dir,manifest,warnings) -> select(opts,dir,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See susie-tools condition-list --help.");
            return 2;
        }
    }

    private static void select(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                               List<String> warnings) throws IOException {
        String format = FollowupSupport.required(opts,"format");
        String columns = switch (format) {
            case "conditional" -> "set_id variant_id conditional_pip";
            case "worker" -> "set_index set_id effect_index variant_index variant_id alpha";
            case "effects" -> "effect_index variant_id alpha in_credible_set";
            default -> throw new IOException("Use --format conditional, worker or effects");
        };
        String ties = opts.getOrDefault("ties","error");
        if (!Set.of("first","error").contains(ties)) throw new IOException("Use --ties error or first");
        var pin = PhmTables.input(opts,"input");
        var state = new Selection();
        // The R worker writes unquoted TSV. TDF normally strips spaces, which would merge distinct IDs.
        var parser = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true)
                .setIgnoreSurroundingSpaces(false).setIgnoreEmptyLines(false);
        if (format.equals("worker")) parser.setQuote(null);
        try (var raw = Files.newInputStream(pin.path());
             var data = pin.path().toString().endsWith(".gz") ? new GZIPInputStream(raw) : raw;
             var reader = new BufferedReader(new InputStreamReader(data,StandardCharsets.UTF_8.newDecoder()));
             var rows = parser.get().parse(reader)) {
            var header = rows.getHeaderNames();
            if (header.stream().anyMatch(String::isBlank) || new HashSet<>(header).size() != header.size()
                    || !header.containsAll(List.of(columns.split(" "))))
                throw new IOException("Require unique TSV columns including " + columns);
            for (var row : rows) {
                try {
                    state.accept(row,format);
                } catch (IOException e) {
                    throw new IOException("Record " + row.getRecordNumber() + ". " + e.getMessage(),e);
                }
            }
        }
        pin.check();
        if (!Map.of("input",pin.sha256()).equals(manifest.get("input_sha256"))
                || !pin.sha256().equals(FollowupSupport.hash(pin.path())))
            throw new IOException("Input changed during selection");
        manifest.put("ties",ties);
        state.write(dir,ties.equals("first"),manifest,warnings);
    }

    private static final class SetLead {
        final String effect;
        final Set<String> variants = new HashSet<>();
        String lead;
        double max = -1, mass;
        long record;
        int ties, members;

        SetLead(String effect) { this.effect = effect; }

        void add(String id, boolean member, double alpha, long row) throws IOException {
            if (!variants.add(id)) throw new IOException("Repeated variant ID in one set or effect: " + id);
            mass += alpha;
            if (mass > 1 + 1e-8)
                throw new IOException("Effect probabilities sum above one. Check set IDs and within-effect probabilities");
            if (!member) return;
            members++;
            if (alpha > max) {
                lead = id;
                max = alpha;
                record = row;
                ties = 1;
            } else if (alpha == max) ties++;
        }
    }

    private static final class Selection {
        final Map<String,SetLead> groups = new LinkedHashMap<>();
        final Map<String,String> setIndices = new HashMap<>(), setNames = new HashMap<>(), effects = new HashMap<>();
        final Map<String,String> variantIndices = new HashMap<>(), variantNames = new HashMap<>();
        long records;

        void accept(CSVRecord row, String format) throws IOException {
            if (!row.isConsistent()) throw new IOException("TSV field count differs from the header");
            String variant = row.get("variant_id");
            SusieWorkflowFiles.exactIdentity(variant);
            String effect = format.equals("conditional") ? "." : index(row,"effect_index");
            String set = format.equals("effects") ? effect : row.get("set_id");
            SusieWorkflowFiles.exactIdentity(set);
            SetLead lead = groups.computeIfAbsent(set,key -> new SetLead(effect));
            if (format.equals("worker")) {
                String si = index(row,"set_index"), vi = index(row,"variant_index");
                if (!lead.effect.equals(effect)) throw new IOException("Effect changed within set " + set);
                bind(effects,effect,set);
                bind(setIndices,si,set);
                bind(setNames,set,si);
                bind(variantIndices,vi,variant);
                bind(variantNames,variant,vi);
            }
            boolean member = true;
            if (format.equals("effects")) {
                member = switch (row.get("in_credible_set")) {
                    case "true" -> true;
                    case "false" -> false;
                    default -> throw new IOException("Expected true or false for in_credible_set");
                };
            }
            String key = format.equals("conditional") ? "conditional_pip" : "alpha";
            double alpha = SusieWorkflowFiles.number(row.get(key));
            if (alpha < 0 || alpha > 1) throw new IOException("Use " + key + " between 0 and 1");
            lead.add(variant,member,alpha,row.getRecordNumber());
            records++;
        }

        void write(Path dir, boolean first, Map<String,Object> manifest, List<String> warnings) throws IOException {
            if (groups.isEmpty()) throw new IOException("No credible sets. Check the source fit before conditioning");
            var unique = new LinkedHashMap<String,Integer>();
            int tied = 0;
            try (var audit = VariantScoreAnalysis.output(dir,"leads.tsv","set_id","effect_index","variant_id",
                    "conditional_pip","members","tied_maxima","source_record","condition_index","duplicate_lead")) {
                for (var entry : groups.entrySet()) {
                    String set = entry.getKey();
                    SetLead lead = entry.getValue();
                    if (lead.max <= 0) throw new IOException("Set " + set + " has no member with positive probability");
                    if (lead.ties > 1) {
                        if (!first) throw new IOException("Tied maximum in set " + set
                                + ". Resolve the tie or explicitly choose --ties first");
                        tied++;
                    }
                    if (lead.lead.codePoints().anyMatch(c -> Character.isWhitespace(c)
                            || Character.isSpaceChar(c) || c == 0xfeff))
                        throw new IOException("Selected variant at record " + lead.record
                                + " contains whitespace or a byte order mark. Supply an exact exportable identifier");
                    boolean duplicate = unique.containsKey(lead.lead);
                    int index = unique.computeIfAbsent(lead.lead,key -> unique.size() + 1);
                    audit.printRecord(set,lead.effect,lead.lead,lead.max,lead.members,lead.ties,lead.record,index,duplicate);
                }
            }
            try (var list = Files.newBufferedWriter(dir.resolve("condition-list.txt"),StandardCharsets.UTF_8)) {
                for (String id : unique.keySet()) { list.write(id); list.write('\n'); }
            }
            int duplicates = groups.size() - unique.size();
            if (tied > 0) warnings.add(tied + " sets had tied maxima. --ties first selected by input order. Review leads.tsv.");
            if (duplicates > 0) warnings.add(duplicates + " repeated leads across sets. Each variant appears once in "
                    + "condition-list.txt in first-set order. Review duplicate_lead and condition_index in leads.tsv.");
            manifest.put("input_records",records);
            manifest.put("credible_sets",groups.size());
            manifest.put("conditioning_variants",unique.size());
            manifest.put("tied_sets",tied);
            manifest.put("duplicate_leads",duplicates);
        }
    }

    private static String index(CSVRecord row, String key) throws IOException {
        String text = row.get(key);
        try {
            int value = Integer.parseInt(text);
            if (value > 0 && Integer.toString(value).equals(text)) return text;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected a positive integer for " + key);
    }

    private static void bind(Map<String,String> mapping, String key, String value) throws IOException {
        String previous = mapping.putIfAbsent(key,value);
        if (previous != null && !previous.equals(value))
            throw new IOException("Inconsistent set, effect or variant identity for " + key);
    }
}
