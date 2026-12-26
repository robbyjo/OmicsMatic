/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;
import org.jlinalg.sequence.GtfImport;
import org.jlinalg.sequence.GtfImport.Feature;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Resolve coding transcripts across the entire gene before examining any alleles. */
final class VepTranscriptMap {
    static final String HELP = """
        vep-tools transcript-map --input GENES.gtf[.gz] --policy POLICY --out NEW
          POLICY: mane-canonical | mane-appris-canonical | mane-canonical-appris | mane-consensus
          Optional --reference gencode-v39 verifies the original human GRCh38 release 39 GTF.gz.
          Optional --ids exact (default) or stable (versioned human Ensembl identifiers only).
          Supply a complete GENCODE GTF. Check genes.tsv and WARNINGS.md before using targets.tsv.
          Ambiguous genes have no assignment. See docs/literature/vep-transcript-map.md.
        """;
    private static final String V39 = "bcb44a66c1cf567c8ebc941a12d3fe9565710d8aee10b0833a6f5b47d63c5c3a";
    private static final Set<String> FLAGS = Set.of("input","policy","reference","ids","out");
    private static final Set<String> POLICIES = Set.of("mane-canonical","mane-appris-canonical",
            "mane-canonical-appris","mane-consensus");
    private static final Pattern VERSION = Pattern.compile("(ENS[GT][0-9]+)\\.[0-9]+(_PAR_Y)?");
    private static final Pattern FIELD = Pattern.compile("[A-Za-z0-9_][A-Za-z0-9_.:-]*");
    private static final String MANE = "MANE_SELECT", CANONICAL = "GENCODE_CANONICAL";

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.equals(args,new String[]{"--help"})) {
            out.print(HELP);
            return 0;
        }
        try {
            var o = options(args,FLAGS);
            return VariantScoreAnalysis.execute("vep-tools","transcript-map",o,out,err,
                    (dir,m,w) -> new VepTranscriptMap(o).build(o,dir,m,w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". Check vep-tools transcript-map --help.");
            return 2;
        }
    }

    private final String policy;
    private final boolean stable;
    private final Map<String,Gene> genes = new TreeMap<>();
    private final Set<String> transcripts = new HashSet<>();
    private int coding, otherType;

    private VepTranscriptMap(Map<String,String> o) throws IOException {
        policy = required(o,"policy");
        if (!POLICIES.contains(policy))
            throw new IOException("Unknown --policy. See vep-tools transcript-map --help");
        stable = switch (o.getOrDefault("ids","exact")) {
            case "exact" -> false;
            case "stable" -> true;
            default -> throw new IOException("Use --ids exact or stable");
        };
    }

    private void build(Map<String,String> o, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        Path input = Path.of(required(o,"input"));
        boolean pinned = o.containsKey("reference");
        if (pinned && !"gencode-v39".equals(o.get("reference")))
            throw new IOException("Only --reference gencode-v39 is supported");
        if (Files.notExists(input)) throw new Unavailable("Missing --input GTF " + input);
        if (!Files.isRegularFile(input,LinkOption.NOFOLLOW_LINKS))
            throw new IOException("Provide a regular GTF file");
        String digest = hash(input);
        if (pinned && !V39.equals(digest))
            throw new IOException("GENCODE checksum mismatch. Supply the unmodified gencode.v39.annotation.gtf.gz");
        manifest.put("input_file_sha256",digest);
        manifest.put("reference",pinned ? "gencode-v39" : "user-supplied");
        manifest.put("transcript_policy",policy);
        manifest.put("identifier_mode",stable ? "stable" : "exact");
        try (var stream = new BufferedInputStream(Files.newInputStream(input))) {
            stream.mark(2);
            boolean gzip = stream.read()==31 && stream.read()==139;
            stream.reset();
            if (!gzip && input.toString().endsWith(".gz"))
                throw new IOException("Expected a gzip stream for .gz input");
            try (var reader = new BufferedReader(new InputStreamReader(
                    gzip ? new GZIPInputStream(stream,65536) : stream,StandardCharsets.UTF_8.newDecoder()),65536)) {
                manifest.put("gtf_features",GtfImport.read(reader,this::accept));
            }
        }
        if (genes.isEmpty()) throw new IOException("No transcript records. Supply a complete GENCODE GTF");
        if (!hash(input).equals(digest)) throw new IOException("GTF changed during analysis");
        manifest.put("transcript_rows",transcripts.size());
        manifest.put("eligible_transcripts",coding);
        manifest.put("gene_count",genes.size());
        manifest.put("coding_transcripts_outside_coding_genes",otherType);
        write(dir,manifest,warnings);
    }

    private static String value(Feature f, String key) throws IOException {
        var v = f.attributes().get(key);
        if (v==null || v.size()!=1 || !FIELD.matcher(v.get(0)).matches() || v.get(0).equals("NA"))
            throw new IOException("Require one valid " + key + " at GTF line " + f.line());
        return v.get(0);
    }

    private String key(String raw, char type, long line) throws IOException {
        if (!stable) return raw;
        var m = VERSION.matcher(raw);
        if (!m.matches() || raw.charAt(3)!=type)
            throw new IOException("Expected a versioned Ensembl " + (type=='G' ? "gene" : "transcript")
                    + " ID for stable projection at GTF line " + line);
        return m.group(1) + Objects.toString(m.group(2),"");
    }

    private void accept(Feature f) throws IOException {
        if (!f.type().equals("transcript")) return;
        String sourceGene = value(f,"gene_id"), sourceTranscript = value(f,"transcript_id");
        String gene = key(sourceGene,'G',f.line()), tx = key(sourceTranscript,'T',f.line());
        String kind = value(f,"gene_type"), type = value(f,"transcript_type");
        if (!transcripts.add(tx))
            throw new IOException("Repeated transcript ID or identifier collision at GTF line " + f.line());
        var g = genes.computeIfAbsent(gene,k -> new Gene(sourceGene,kind,f.seqname(),f.strand()));
        if (!g.source.equals(sourceGene) || !g.kind.equals(kind)
                || !g.contig.equals(f.seqname()) || !g.strand.equals(f.strand()))
            throw new IOException("Inconsistent gene locus, type or identifier collision at GTF line " + f.line());
        g.total++;
        if (!type.equals("protein_coding")) return;
        if (!kind.equals("protein_coding")) {
            otherType++;
            return;
        }
        g.coding++;
        coding++;
        var tags = f.attributes().getOrDefault("tag",List.of());
        var candidate = new Candidate(tx,sourceTranscript);
        if (tags.contains("MANE_Select")) g.mane.add(candidate);
        if (tags.contains("Ensembl_canonical")) g.canonical.add(candidate);
        int grade = 0;
        for (String tag : tags) {
            if (!tag.startsWith("appris_principal")) continue;
            if (!tag.matches("appris_principal_[1-5]") || grade!=0)
                throw new IOException("Expected one numbered APPRIS principal grade at GTF line " + f.line());
            grade = tag.charAt(tag.length()-1)-'0';
        }
        if (grade!=0) {
            if (grade<g.grade) {
                g.grade=grade;
                g.appris.clear();
            }
            if (grade==g.grade) g.appris.add(candidate);
        }
    }

    private record Candidate(String id, String original) {}
    private record Choice(String status, String transcript, String priority, String original) {
        static Choice held(String status) { return new Choice(status,"","",""); }
        static Choice from(List<Candidate> group, String priority) {
            if (group.isEmpty()) return held("NO_TARGET");
            if (group.size()!=1) return held("AMBIGUOUS");
            Candidate c = group.get(0);
            return new Choice("SELECTED",c.id,priority,c.original);
        }
    }

    private static final class Gene {
        final String source, kind, contig, strand;
        final List<Candidate> mane = new ArrayList<>(), canonical = new ArrayList<>(), appris = new ArrayList<>();
        int total, coding, grade = Integer.MAX_VALUE;

        Gene(String source, String kind, String contig, String strand) {
            this.source=source;
            this.kind=kind;
            this.contig=contig;
            this.strand=strand;
        }

        Choice resolve(String policy) {
            if (coding==0) return Choice.held("NO_CODING_TRANSCRIPT");
            if (!mane.isEmpty()) return Choice.from(mane,MANE);
            if (policy.equals("mane-canonical") || appris.isEmpty())
                return Choice.from(canonical,CANONICAL);
            if (policy.equals("mane-canonical-appris") && !canonical.isEmpty())
                return Choice.from(canonical,CANONICAL);
            if (policy.equals("mane-consensus") && !canonical.isEmpty()) {
                if (appris.size()!=1 || canonical.size()!=1) return Choice.held("AMBIGUOUS");
                if (!appris.get(0).equals(canonical.get(0))) return Choice.held("DISAGREEMENT");
            }
            return Choice.from(appris,"APPRIS_PRINCIPAL_" + grade);
        }

        static String originals(List<Candidate> group) {
            if (group.isEmpty()) return "";
            if (group.size()==1) return group.get(0).original;
            return String.join(",",group.stream().map(Candidate::original).sorted().toList());
        }
    }

    private void write(Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        var statuses = new TreeMap<String,Integer>();
        var priorities = new TreeMap<String,Integer>();
        try (var targets = output(dir,"targets.tsv","gene","transcript","priority");
             var audit = output(dir,"genes.tsv","gene","status","transcript","priority",
                     "source_gene","source_transcript","gene_type","contig","strand","transcripts","eligible",
                     "mane_ids","canonical_ids","best_appris_grade","best_appris_ids")) {
            for (var entry : genes.entrySet()) {
                String id = entry.getKey();
                Gene g = entry.getValue();
                Choice choice = g.resolve(policy);
                statuses.merge(choice.status,1,Integer::sum);
                if (choice.status.equals("SELECTED")) {
                    targets.printRecord(id,choice.transcript,choice.priority);
                    priorities.merge(choice.priority,1,Integer::sum);
                }
                audit.printRecord(id,choice.status,choice.transcript,choice.priority,g.source,choice.original,
                        g.kind,g.contig,g.strand,g.total,g.coding,Gene.originals(g.mane),Gene.originals(g.canonical),
                        g.appris.isEmpty() ? "" : Integer.toString(g.grade),Gene.originals(g.appris));
            }
        }
        manifest.put("gene_status_counts",statuses);
        manifest.put("target_priorities",priorities);
        manifest.put("targets_sha256",hash(dir.resolve("targets.tsv")));
        manifest.put("genes_sha256",hash(dir.resolve("genes.tsv")));
        if (priorities.isEmpty())
            warnings.add("NO TARGETS. Withhold downstream selection. Check the gene and transcript types, tags and reference release.");
        for (String reason : List.of("AMBIGUOUS","DISAGREEMENT","NO_TARGET","NO_CODING_TRANSCRIPT"))
            if (statuses.containsKey(reason))
                warnings.add(reason + ". Excluded " + statuses.get(reason) + " genes. Review genes.tsv before using targets.tsv.");
        if (otherType!=0)
            warnings.add("GENE TYPE. Excluded " + otherType + " protein-coding transcripts outside protein-coding genes.");
        if (stable)
            warnings.add("VERSION PROJECTION. Check source_gene and source_transcript before joining unversioned IDs. Use the same release. _PAR_Y is retained.");
        if (!policy.equals("mane-canonical"))
            warnings.add("APPRIS POLICY. " + policy + " is an explicit fallback choice. Verify study-specific priorities before interpreting results.");
        warnings.add("GENE-WIDE MAP. Verify complete gene coverage, release and ID format. Never promote a local fallback if the mapped transcript does not overlap the variant.");
    }
}
