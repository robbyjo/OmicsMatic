/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonArray;
import com.google.gson.JsonElement;
import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import com.google.gson.Strictness;
import com.google.gson.stream.JsonReader;
import com.google.gson.stream.JsonToken;
import java.io.IOException;
import java.net.URI;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;

/** File roles and sample structures from AlignmentWorkflow, BreakpointWorkflow and DestructWorkflow. */
final class MondrianNativeManifest {
    private MondrianNativeManifest() {}
    private static final List<String> WORKFLOWS = List.of("AlignmentWorkflow", "BreakpointWorkflow", "DestructWorkflow");
    private static final List<String> COMMON = List.of("reference", "reference_fa_fai", "reference_fa_amb",
            "reference_fa_ann", "reference_fa_bwt", "reference_fa_pac", "reference_fa_sa");
    private static final List<String> BREAKPOINT = List.of("reference_gtf", "reference_fa_1_ebwt",
            "reference_fa_2_ebwt", "reference_fa_3_ebwt", "reference_fa_4_ebwt", "reference_fa_rev_1_ebwt",
            "reference_fa_rev_2_ebwt", "repeats_satellite_regions", "dgv");
    private record Input(String sample, String cell, String flowcell, String lane, String genome, String version,
                         String role, String file) {}
    private record Context(String sample, String cell, String flowcell, String lane, String genome, String version) {
        static Context sample(String sample) { return new Context(sample,"","","","",""); }
    }

    /** Returns a WDL inputs object ready to stage; remote URIs are left to the selected execution backend. */
    static JsonObject bind(Path inputs, String workflowNamespace) throws IOException {
        var doc = new Document(inputs, true, workflowNamespace);
        doc.project();
        return doc.root;
    }

    static void report(Path inputs, boolean check, Path work, Map<String,Object> manifest, List<String> warnings) throws IOException {
        var doc = new Document(inputs, check, null);
        doc.project();
        try (var table = VariantScoreAnalysis.output(work, "inputs.tsv", "workflow", "sample_id", "cell_id",
                "flowcell_id", "lane_id", "genome_name", "genome_version", "role", "path")) {
            for (var row : doc.rows) table.printRecord(doc.workflow, row.sample, row.cell, row.flowcell,
                    row.lane, row.genome, row.version, row.role, row.file);
        }
        manifest.put("workflow_namespace", doc.workflow);
        manifest.put("file_role_rows", doc.rows.size());
        manifest.put("local_file_existence_checked", check);
        manifest.put("remote_uris", doc.remote);
        manifest.put("sample_ids", doc.samples);
        manifest.put("cell_entries", doc.cellEntries);
        manifest.put("lane_entries", doc.laneEntries);
        manifest.put("chromosomes", doc.chromosomes);
        warnings.addAll(doc.warnings);
    }

    private static final class Document {
        private final JsonObject root;
        private final String workflow;
        private final Path base;
        private final boolean bind;
        private final List<Input> rows = new ArrayList<>();
        private final List<String> warnings = new ArrayList<>();
        private final LinkedHashSet<String> samples = new LinkedHashSet<>();
        private final List<String> chromosomes = new ArrayList<>();
        private int cellEntries, laneEntries, remote;

        Document(Path inputs, boolean bind, String requested) throws IOException {
            this.base = inputs.toAbsolutePath().normalize().getParent();
            this.bind = bind;
            try (var reader = new JsonReader(Files.newBufferedReader(inputs))) {
                reader.setStrictness(Strictness.STRICT);
                JsonElement data = JsonParser.parseReader(reader);
                if (!data.isJsonObject() || reader.peek() != JsonToken.END_DOCUMENT) {
                    throw new IOException("Supply a single WDL input JSON object");
                }
                root = data.getAsJsonObject();
            } catch (com.google.gson.JsonParseException e) {
                throw new IOException("Invalid WDL input JSON. Check quoting and field types", e);
            }
            List<String> found = WORKFLOWS.stream().filter(w -> root.keySet().stream()
                    .anyMatch(k -> k.startsWith(w + "."))).toList();
            if (found.size() != 1) throw new IOException("Use fully qualified inputs for exactly one of " + WORKFLOWS);
            workflow = found.get(0);
            if (requested != null && !workflow.equals(requested)) {
                throw new IOException("Inputs describe " + workflow + " but the selected WDL is " + requested);
            }
        }

        void project() throws IOException {
            String prefix = workflow + ".";
            if (bind && root.has(prefix + "filename_prefix") && !root.get(prefix + "filename_prefix").isJsonNull()) {
                identifier(string(root, prefix + "filename_prefix"), "filename_prefix");
            }
            Context shared = Context.sample("");
            boolean align = workflow.equals("AlignmentWorkflow");
            references(object(root.get(prefix + "reference"), prefix + "reference"), "reference", align);
            if (align) {
                for (var ref : array(root, prefix + "supplementary_references")) {
                    references(object(ref, "supplementary_references[]"), "supplementary_reference", true);
                }
                file(root, prefix + "metadata_yaml", "metadata_yaml", shared);
                alignment(prefix);
                return;
            }
            file(root, prefix + "normal_bam", "normal_bam", shared);
            file(root, prefix + "normal_bai", "normal_bai", shared);
            if (workflow.equals("DestructWorkflow")) {
                var ctx = Context.sample(identifier(string(root, prefix + "sample_id"), "sample_id"));
                samples.add(ctx.sample);
                for (String k : List.of("tumour_bam", "tumour_bai", "metadata_input")) file(root, prefix + k, k, ctx);
                return;
            }
            for (var c : array(root, prefix + "chromosomes")) chromosomes.add(identifier(string(c, "chromosomes[]"), "chromosomes[]"));
            for (var sample : array(root, prefix + "samples")) {
                var s = object(sample, "samples[]");
                var ctx = Context.sample(identifier(string(s, "sample_id"), "sample_id"));
                if (!samples.add(ctx.sample)) warnings.add("Repeated sample_id " + ctx.sample
                        + ". All entries are retained. Verify the sample manifest before execution.");
                for (String k : List.of("tumour", "tumour_bai", "metadata_input")) file(s, k, k, ctx);
            }
            if (samples.isEmpty()) warnings.add("The breakpoint sample array is empty. Supply tumour samples before calling breakpoints.");
        }

        private void alignment(String prefix) throws IOException {
            var cellIds = new HashSet<String>();
            for (var cell : array(root, prefix + "fastq_files")) {
                var c = object(cell, "fastq_files[]");
                String id = identifier(string(c, "cell_id"), "cell_id");
                cellEntries++;
                if (!cellIds.add(id)) warnings.add("Repeated cell_id " + id + ". Review the alignment input entries.");
                var lanes = array(c, "lanes");
                if (lanes.isEmpty()) warnings.add("Cell " + id + " has no lanes. Supply its paired FASTQs before alignment.");
                var seen = new HashSet<List<String>>();
                for (var lane : lanes) {
                    var l = object(lane, "lanes[]");
                    var ctx = new Context("", id, identifier(string(l, "flowcell_id"), "flowcell_id"), identifier(string(l, "lane_id"), "lane_id"), "", "");
                    if (!seen.add(List.of(ctx.flowcell, ctx.lane))) warnings.add("Repeated flowcell/lane pair for " + id
                            + ". Both pairs are retained. Check the input libraries.");
                    laneEntries++;
                    file(l, "fastq1", "fastq1", ctx);
                    file(l, "fastq2", "fastq2", ctx);
                }
            }
            if (cellEntries == 0) warnings.add("No cells in fastq_files. Supply cells and paired lanes before alignment.");
        }

        private void references(JsonObject ref, String role, boolean align) throws IOException {
            var ctx = align ? new Context("", "", "", "", identifier(string(ref, "genome_name"), "genome_name"), identifier(string(ref, "genome_version"), "genome_version"))
                    : Context.sample("");
            for (String k : COMMON) file(ref, k, role + "." + k, ctx);
            if (!align) for (String k : BREAKPOINT) file(ref, k, role + "." + k, ctx);
            String optional = align ? "reference_fa_alt" : "blacklist_bed";
            if (ref.has(optional) && !ref.get(optional).isJsonNull()) file(ref, optional, role + "." + optional, ctx);
        }

        private String identifier(String value, String role) throws IOException {
            if (bind && !value.matches("[A-Za-z0-9_][A-Za-z0-9_.:+-]*")) {
                throw new IOException("WDL " + role + " must begin with a letter, digit or underscore and contain only letters, digits, underscores, dots, colons, plus or minus");
            }
            return value;
        }

        private void file(JsonObject container, String key, String role, Context context) throws IOException {
            String value = string(container, key);
            // A drive-letter path has a colon but no URI authority. Keep remote URIs for WDL backends.
            boolean uri = value.matches("^[A-Za-z][A-Za-z0-9+.-]*://.*");
            boolean localFileUri = uri && value.regionMatches(true, 0, "file:", 0, 5);
            if (uri && !localFileUri) remote++;
            else if (bind) {
                Path p;
                try { p = localFileUri ? Path.of(URI.create(value)) : base.resolve(value); }
                catch (IllegalArgumentException ex) { throw new IOException("Invalid local path for WDL role " + role, ex); }
                if (!Files.isRegularFile(p)) throw new NoSuchFileException(p.toString());
                if (!Files.isReadable(p)) throw new IOException("WDL input file is unreadable for " + role + " at " + p);
                value = p.toRealPath().toString();
                container.addProperty(key, value);
            }
            rows.add(new Input(context.sample, context.cell, context.flowcell, context.lane, context.genome,
                    context.version, role, value));
        }
    }

    private static JsonObject object(JsonElement e, String role) throws IOException {
        if (e == null || !e.isJsonObject()) throw new IOException("Supply a JSON object for " + role);
        return e.getAsJsonObject();
    }

    private static JsonArray array(JsonObject obj, String key) throws IOException {
        var e = obj.get(key);
        if (e == null || !e.isJsonArray()) throw new IOException("Supply a JSON array for " + key);
        return e.getAsJsonArray();
    }

    private static String string(JsonObject obj, String key) throws IOException { return string(obj.get(key), key); }

    private static String string(JsonElement e, String key) throws IOException {
        if (e == null || !e.isJsonPrimitive() || !e.getAsJsonPrimitive().isString() || e.getAsString().isBlank()) {
            throw new IOException("Supply a nonempty string for " + key);
        }
        return e.getAsString();
    }
}
