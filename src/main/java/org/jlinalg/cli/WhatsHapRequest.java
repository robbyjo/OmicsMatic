/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete declared read-based phase/haplotag batches, without sample/region selectors. */
final class WhatsHapRequest {
    private WhatsHapRequest() { }
    enum Operation { PHASE, HAPLOTAG, PHASE_AND_HAPLOTAG;
        boolean phase() { return this != HAPLOTAG; }
        boolean tag() { return this != PHASE; }
    }
    enum ReferencePolicy { REQUIRE_MATCH, REPORT_AND_PRESERVE }
    record Reference(Path fasta, Path fai) { }
    record Alignment(Path file, Path index, String format, String indexFormat) { }
    record Phase(int mappingQuality, int downsampling, boolean onlySnvs, boolean ignoreReadGroups) { }
    record Tag(boolean ignoreReadGroups, boolean supplementary, boolean ignoreLinkedReads, int linkedDistance) { }
    record Task(String id, Path variants, Reference reference, List<Alignment> alignments, Phase phase, Tag tag) {
        Task { alignments = List.copyOf(alignments); }
    }
    record Limits(long wallMillis, int tasks, int alignments, long inputBytes, long fileBytes,
            long decodedVcfBytes, long variants, long genotypes, int samples, long records,
            long reportRows, int lineCharacters, int contigs, int readGroups, long contigBases,
            NextflowProcess.Limits process) {
        WhatsHapVariants.Limits vcf() {
            return new WhatsHapVariants.Limits(fileBytes, decodedVcfBytes, variants, genotypes, samples,
                    lineCharacters, 100000, 100000000, 65536, 65536, contigs);
        }
        WhatsHapAlignments.Limits bam() {
            return new WhatsHapAlignments.Limits(records, contigs, readGroups, 100000000, contigBases);
        }
    }
    record Request(Path runtime, String edition, Operation operation, ReferencePolicy referencePolicy, List<Task> tasks, Limits limits) {
        Request { tasks = List.copyOf(tasks); }
    }
    static Path path(Object value) throws IOException {
        try {
            Path path = Path.of(text(value));
            if (!path.isAbsolute() || !path.normalize().equals(path)) throw new IOException("Require absolute normalized literal WhatsHap paths");
            return path;
        } catch (InvalidPathException invalid) { throw new IOException("Invalid literal WhatsHap path", invalid); }
    }
    static boolean bool(Object value) throws IOException {
        if (!(value instanceof Boolean b)) throw new IOException("Require an explicit Boolean scientific option");
        return b;
    }
    static Request parse(Object value) throws IOException {
        var d = object(value);
        keys(d, "schema_version", "runtime_binding", "edition", "operation", "genotype_policy", "reference_allele_policy", "tasks", "limits");
        integer(d.get("schema_version"), 1, 1);
        String edition = text(d.get("edition"));
        if (!Set.of("2.3", "2.4").contains(edition)) throw new NextflowProcess.Unavailable("Require explicit original WhatsHap edition2.3 or2.4; no author-version substitution");
        Operation operation;
        try { operation = Operation.valueOf(text(d.get("operation"))); }
        catch (IllegalArgumentException bad) { throw new IOException("Require PHASE, HAPLOTAG or PHASE_AND_HAPLOTAG", bad); }
        if (!text(d.get("genotype_policy")).equals("TRUST_INPUT_GT"))
            throw new NextflowProcess.Unavailable("This adapter preserves trusted input GT; genotype-changing and pedigree inference require separately qualified workflows");
        ReferencePolicy referencePolicy;
        try { referencePolicy=ReferencePolicy.valueOf(text(d.get("reference_allele_policy"))); }
        catch(IllegalArgumentException bad){throw new IOException("Require explicit REQUIRE_MATCH or REPORT_AND_PRESERVE reference-allele policy",bad);}
        var l = object(d.get("limits"));
        keys(l, "wall_ms", "tasks", "alignments", "input_bytes", "file_bytes", "decoded_vcf_bytes", "variants",
                "genotypes", "samples", "alignment_records", "report_rows", "line_characters", "contigs", "read_groups", "contig_bases", "process");
        var limits = new Limits(integer(l.get("wall_ms"), 1, 604800000), (int)integer(l.get("tasks"), 1, 10000),
                (int)integer(l.get("alignments"), 1, 100000), integer(l.get("input_bytes"), 1, 1000000000000L),
                integer(l.get("file_bytes"), 1, 1000000000000L), integer(l.get("decoded_vcf_bytes"), 1, 1000000000000L),
                integer(l.get("variants"), 1, Long.MAX_VALUE), integer(l.get("genotypes"), 1, Long.MAX_VALUE),
                (int)integer(l.get("samples"), 1, 1000000), integer(l.get("alignment_records"), 0, Long.MAX_VALUE),
                integer(l.get("report_rows"), 0, Long.MAX_VALUE), (int)integer(l.get("line_characters"), 64, 100000000),
                (int)integer(l.get("contigs"), 1, 1000000), (int)integer(l.get("read_groups"), 0, 1000000),
                integer(l.get("contig_bases"), 1, Integer.MAX_VALUE), process(l.get("process")));
        var tasks = new ArrayList<Task>(); var ids = new HashSet<String>(); int totalAlignments = 0;
        for (Object item : list(d.get("tasks"))) {
            if (tasks.size() == limits.tasks) throw new IOException("Complete declared task cohort exceeds capacity; no task prefix admitted");
            var task = object(item); keys(task, "id", "variants", "reference", "alignments", "phase_options", "haplotag_options");
            String id = text(task.get("id"));
            if (id.isBlank() || id.length() > 1024 || id.chars().anyMatch(Character::isISOControl) || !ids.add(id))
                throw new IOException("Require unique literal task IDs; IDs are not used as output paths");
            Reference reference = null;
            if (task.get("reference") != null) {
                var ref = object(task.get("reference")); keys(ref, "fasta", "fai");
                reference = new Reference(path(ref.get("fasta")), path(ref.get("fai")));
            }
            var alignments = new ArrayList<Alignment>(); var files = new HashSet<Path>();
            for (Object input : list(task.get("alignments"))) {
                if (++totalAlignments > limits.alignments) throw new IOException("Complete alignment cohort exceeds capacity");
                var row = object(input); keys(row, "file", "index", "format", "index_format");
                String format = text(row.get("format")), indexFormat = text(row.get("index_format"));
                if (!(format.equals("BAM") && Set.of("BAI", "CSI").contains(indexFormat)
                        || format.equals("CRAM") && indexFormat.equals("CRAI"))) throw new IOException("Require explicit BAM/BAI-or-CSI or CRAM/CRAI transport");
                if (format.equals("CRAM") && reference == null) throw new NextflowProcess.Unavailable("CRAM requires an explicit local reference; remote/cache reference lookup is not admitted");
                Path file = path(row.get("file")), index = path(row.get("index"));
                if (!files.add(file) || file.equals(index)) throw new IOException("Repeated original alignment or reused alignment/index path");
                alignments.add(new Alignment(file, index, format, indexFormat));
            }
            if (alignments.isEmpty()) throw new IOException("Every task requires its complete nonempty alignment list");
            Phase phase = null; Tag tag = null;
            if (operation.phase()) {
                var p = object(task.get("phase_options")); keys(p, "mapping_quality", "internal_downsampling", "only_snvs", "ignore_read_groups");
                phase = new Phase((int)integer(p.get("mapping_quality"), 0, 255), (int)integer(p.get("internal_downsampling"), 1, 23), bool(p.get("only_snvs")), bool(p.get("ignore_read_groups")));
            } else if (task.get("phase_options") != null) throw new IOException("HAPLOTAG requires explicit phase_options:null; unused scientific settings are not applied");
            if (operation.tag()) {
                var p = object(task.get("haplotag_options")); keys(p, "ignore_read_groups", "tag_supplementary", "ignore_linked_reads", "linked_read_distance_cutoff");
                tag = new Tag(bool(p.get("ignore_read_groups")), bool(p.get("tag_supplementary")), bool(p.get("ignore_linked_reads")), (int)integer(p.get("linked_read_distance_cutoff"), 0, Integer.MAX_VALUE));
            } else if (task.get("haplotag_options") != null) throw new IOException("PHASE requires explicit haplotag_options:null");
            tasks.add(new Task(id, path(task.get("variants")), reference, alignments, phase, tag));
        }
        if (tasks.isEmpty()) throw new IOException("An empty task list is not a complete declared cohort");
        return new Request(path(d.get("runtime_binding")), edition, operation, referencePolicy, tasks, limits);
    }
    static NextflowProcess.Limits process(Object value) throws IOException {
        var p = object(value); keys(p, "wall_ms", "address_space_bytes", "cpu_seconds", "file_bytes", "open_files", "workspace_bytes", "file_count", "processes", "threads", "sampled_rss_bytes", "monitor_ms");
        try {
            return new NextflowProcess.Limits(integer(p.get("wall_ms"), 1, 604800000), integer(p.get("address_space_bytes"), 16777216, 1099511627776L),
                    integer(p.get("cpu_seconds"), 1, 604800), integer(p.get("file_bytes"), 1, 1000000000000L), (int)integer(p.get("open_files"), 8, 1048576),
                    integer(p.get("workspace_bytes"), 1, 1000000000000L), (int)integer(p.get("file_count"), 4, 1000000), (int)integer(p.get("processes"), 1, 4096),
                    (int)integer(p.get("threads"), 1, 1048576), integer(p.get("sampled_rss_bytes"), 1, 1099511627776L), (int)integer(p.get("monitor_ms"), 1, 1000));
        } catch (IllegalArgumentException invalid) { throw new IOException("Invalid explicit WhatsHap process capacities", invalid); }
    }
}
