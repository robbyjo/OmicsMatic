/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;

/** Compare the declared BAM cell roster and leading records with a released study roster. */
final class MondrianBamAudit {
    private static final String HELP = """
            mondrian bam-audit --bam FILE --out NEW [--records N] [--prefix true]
                [--cells cell-support.tsv --run-accession RUN]
            Audit the header and up to N leading records in file order (default 1000, 0 for header only).
            For an unchanged leading byte range, pass --prefix true and provide enough bytes for N records.
            Supply cell-support.tsv from mondrian study to compare a single run's released cells.
            """;

    private static final class Cell {
        int declarations;
        long tagged, named;
        Long support;
    }
    private final SortedMap<String,Cell> cells = new TreeMap<>();
    private final SortedMap<String,Long> counts = new TreeMap<>();
    private final SortedMap<String,Long> observedGroups = new TreeMap<>();

    private MondrianBamAudit() {}

    static int run(String[] raw, PrintStream out, PrintStream err) {
        if (raw.length == 1 || Arrays.asList(raw).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var args = FollowupSupport.options(Arrays.copyOfRange(raw,1,raw.length),
                    Set.of("bam","out","records","prefix","cells","run-accession"));
            int limit = FollowupSupport.integer(args,"records",1000,0,Integer.MAX_VALUE);
            String mode = args.getOrDefault("prefix","false");
            if (!Set.of("true","false").contains(mode)) throw new IllegalArgumentException("--prefix takes true or false");
            if (args.containsKey("cells") != args.containsKey("run-accession"))
                throw new IllegalArgumentException("Supply --cells and --run-accession together");
            Path bam = Path.of(FollowupSupport.required(args,"bam"));
            var status = new int[]{0};
            FollowupSupport.transaction(args,"mondrian-bam-audit",(stage,manifest) -> {
                Path products = Files.createDirectory(stage.resolve("products"));
                String warning = null;
                try {
                    var audit = new MondrianBamAudit();
                    if (args.containsKey("cells"))
                        audit.readRoster(Path.of(args.get("cells")), FollowupSupport.required(args,"run-accession"));
                    audit.inspect(bam,products,limit,Boolean.parseBoolean(mode),args.get("run-accession"));
                } catch (NoSuchFileException missing) {
                    status[0] = 3;
                    warning = "SKIP3. Restore the missing input " + missing.getFile() + " and retry in a new directory.";
                } catch (Exception invalid) {
                    status[0] = 2;
                    warning = "FAIL2. " + invalid.getMessage()
                            + ". Verify the BAM and roster. For a byte range, supply enough complete BGZF blocks for the requested records and retry in a new directory.";
                }
                if (warning != null) {
                    FollowupSupport.removeTree(products);
                    Files.writeString(stage.resolve("WARNINGS.md"),warning + "\n");
                    err.println(warning);
                }
                String state = status[0] == 0 ? "completed" : status[0] == 3 ? "skipped" : "failed";
                var json = new com.google.gson.JsonObject();
                json.addProperty("status",state);
                json.addProperty("exit_code",status[0]);
                WarpExomeData.write(stage.resolve("analysis-status.json"),json);
                manifest.put("analysis_status",state);
            });
            if (status[0] == 0) out.println("Wrote header, cell roster and leading-record counts. See products/bam-summary.json.");
            return status[0];
        } catch (Exception invalid) {
            err.println("FAIL2. " + invalid.getMessage() + ". Run mondrian bam-audit --help.");
            return 2;
        }
    }

    private Cell cell(String key) {
        if (key.isBlank() || key.chars().anyMatch(Character::isISOControl))
            throw new IllegalArgumentException("Empty or invalid cell identifier");
        return cells.computeIfAbsent(key,ignored -> new Cell());
    }
    private void readRoster(Path path,String run) throws IOException {
        var format = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get();
        try (var reader = FollowupSupport.textReader(path); var csv = format.parse(reader)) {
            var header = csv.getHeaderNames();
            if (!header.containsAll(List.of("run_accession","cell_id","released_support_rows"))
                    || new HashSet<>(header).size() != header.size())
                throw new IOException("Invalid cell-support.tsv header");
            boolean found = false;
            for (var row : csv) {
                if (!row.isConsistent()) throw new IOException("Wrong column count at row " + row.getRecordNumber());
                if (!run.equals(row.get("run_accession"))) continue;
                found = true;
                var c = cell(row.get("cell_id"));
                long support = Long.parseLong(row.get("released_support_rows"));
                if (support < 0 || c.support != null)
                    throw new IOException("Negative support or duplicate cell in roster for " + run);
                c.support = support;
            }
            if (!found) throw new IOException("No released cells for run " + run);
        }
    }

    private void inspect(Path bam,Path products,int limit,boolean prefix,String run) throws IOException {
        for (String key : List.of("records","mapped","unmapped","duplicates","secondary","supplementary",
                "with_CB","with_qname_cell","tag_name_disagreements","with_RG","unknown_RG"))
            counts.put(key,0L);
        try (var stream = Files.newInputStream(bam);
             var reader = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.STRICT).open(SamInputResource.of(stream))) {
            if (!"bam".equals(reader.type().fileExtension())) throw new IOException("Expected binary BAM input");
            var header = reader.getFileHeader();
            int declarations = 0;
            for (String comment : header.getComments()) {
                String body = comment.startsWith("@CO\t") ? comment.substring(4) : comment;
                if (body.startsWith("CB:")) {
                    cell(body.substring(3)).declarations++;
                    declarations++;
                }
            }
            List<String[]> references = new ArrayList<>();
            for (var seq : header.getSequenceDictionary().getSequences())
                references.add(new String[]{seq.getSequenceName(),Integer.toString(seq.getSequenceLength())});
            FollowupSupport.table(products.resolve("reference_dictionary.tsv"),List.of("sequence","length"),references);
            List<String[]> programs = new ArrayList<>();
            for (var pg : header.getProgramRecords())
                programs.add(new String[]{pg.getId(),str(pg.getProgramName()),str(pg.getProgramVersion()),str(pg.getPreviousProgramGroupId())});
            FollowupSupport.table(products.resolve("programs.tsv"),List.of("id","program","version","previous"),programs);

            if (limit > 0) try (var it = reader.iterator()) {
                while (counts.get("records") < limit && it.hasNext()) observe(it.next(),header);
            }
            if (prefix && counts.get("records") < limit) throw new IOException("The prefix ended before the requested record count");
            List<String[]> groups = new ArrayList<>();
            for (var rg : header.getReadGroups())
                groups.add(new String[]{rg.getId(),str(rg.getSample()),str(rg.getLibrary()),str(rg.getPlatform()),
                        str(rg.getPlatformUnit()),str(rg.getSequencingCenter()),Long.toString(observedGroups.getOrDefault(rg.getId(),0L))});
            FollowupSupport.table(products.resolve("read_groups.tsv"),List.of("id","sample","library","platform","platform_unit","center","sampled_records"),groups);

            long headers = 0, roster = 0, shared = 0, tagged = 0, named = 0, taggedOutside = 0;
            try (var out = Files.newBufferedWriter(products.resolve("cell_evidence.tsv"))) {
                FollowupSupport.row(out,new String[]{"cell_id","header_declarations","sampled_CB_records","sampled_qname_cell_records","released_support_rows"});
                for (var entry : cells.entrySet()) {
                    Cell c = entry.getValue();
                    if (c.declarations > 0) headers++;
                    if (c.support != null) roster++;
                    if (c.declarations > 0 && c.support != null) shared++;
                    if (c.tagged > 0) tagged++;
                    if (c.named > 0) named++;
                    if (c.tagged > 0 && c.declarations == 0) taggedOutside++;
                    FollowupSupport.row(out,new String[]{entry.getKey(),Integer.toString(c.declarations),Long.toString(c.tagged),Long.toString(c.named),str(c.support)});
                }
            }
            var summary = new com.google.gson.JsonObject();
            summary.addProperty("input_scope",prefix ? "leading-byte-range" : "submitted-local-file");
            summary.addProperty("input_bytes",Files.size(bam));
            summary.addProperty("sampling","leading alignment records in file order");
            summary.addProperty("requested_records",limit);
            summary.addProperty("sort_order",header.getSortOrder().name());
            summary.addProperty("reference_sequences",references.size());
            summary.addProperty("read_groups",groups.size());
            summary.addProperty("program_records",programs.size());
            summary.addProperty("comments",header.getComments().size());
            summary.addProperty("cell_declarations",declarations);
            summary.addProperty("declared_cells",headers);
            summary.addProperty("sampled_tagged_cells",tagged);
            summary.addProperty("sampled_qname_cells",named);
            summary.addProperty("sampled_tagged_cells_outside_header",taggedOutside);
            if (run != null) {
                summary.addProperty("run_accession",run);
                summary.addProperty("released_cells",roster);
                summary.addProperty("shared_cells",shared);
                summary.addProperty("header_only_cells",headers-shared);
                summary.addProperty("release_only_cells",roster-shared);
            }
            for (var e : counts.entrySet()) summary.addProperty(e.getKey(),e.getValue());
            WarpExomeData.write(products.resolve("bam-summary.json"),summary);
        }
    }

    private void observe(SAMRecord r,SAMFileHeader header) {
        add("records");
        add(r.getReadUnmappedFlag() ? "unmapped" : "mapped");
        if (r.getDuplicateReadFlag()) add("duplicates");
        if (r.isSecondaryAlignment()) add("secondary");
        if (r.getSupplementaryAlignmentFlag()) add("supplementary");
        String cb = r.getStringAttribute("CB"), rg = r.getStringAttribute("RG");
        int marker = r.getReadName().lastIndexOf(":CB_");
        String named = marker < 0 ? null : r.getReadName().substring(marker+4);
        if (named != null) {
            cell(named).named++;
            add("with_qname_cell");
        }
        if (cb != null) {
            cell(cb).tagged++;
            add("with_CB");
            if (named != null && !cb.equals(named)) add("tag_name_disagreements");
        }
        if (rg != null) {
            add("with_RG");
            observedGroups.merge(rg,1L,Long::sum);
            if (header.getReadGroup(rg) == null) add("unknown_RG");
        }
    }

    private void add(String key) { counts.merge(key,1L,Long::sum); }
    private static String str(Object value) { return value == null ? "" : value.toString(); }
}
