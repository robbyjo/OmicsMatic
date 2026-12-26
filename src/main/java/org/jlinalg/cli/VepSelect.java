/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.genetics.VepConsequences105;
import org.jlinalg.genetics.VepVcf;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Transcript selection on literal VEP records. Never infer assignment from display alleles. */
final class VepSelect {
    static final String HELP = """
        vep-tools --select canonical|mane|mane-canonical|mapped|brava|worst --input ANNOTATED.vcf[.gz] --out NEW
          mane-canonical requires --transcripts MAP.tsv (gene-wide MANE then GENCODE canonical).
          mapped requires --transcripts targets.tsv with one resolved transcript per gene.
          Use vep-tools transcript-map to derive targets from coding GENCODE GTF records.
          brava uses MANE then canonical at this allele and gene, grouping gene versions together.
          worst requires --group allele|allele-gene. All tied Ensembl API105 top ranks survive.
          Optional --original INPUT.vcf verifies rows, sample genotypes and non-CSQ INFO.
          Optional --mask six-term, or --mask p194|p210 with mane-canonical and supplied scores.
        Requires full transcript CSQ with explicit ALLELE_NUM. Only protein_coding transcripts qualify.
        Check audit.tsv and WARNINGS.md before using selected.tsv. Missing is never benign.
        See docs/literature/vep-select.md for required fields, fallback and score rules.
        """;
    private static final Set<String> FLAGS = Set.of("select","input","out","transcripts","original","group","mask");
    private static final Set<String> POLICIES = Set.of("canonical","mane","mane-canonical","mapped","brava","worst");
    static final VepVcf.Limits LIMITS = new VepVcf.Limits(34359738368L, 10000000L, 100000000L, 8388608);
    private static final String[] HEADER = {"input_row","CHROM","POS","ID","REF","allele_number","ALT",
            "annotation_index","Gene","Feature","Consequence","priority","minimum_rank","minimum_terms",
            "group_gene","decision","mask","category","evidence","raw_CSQ"};

    private record Target(String transcript, String priority) {}
    private record Key(int allele, String gene) {}
    private record Entry(VepVcf.Annotation source, Key key, String reason, String priority,
                         int rank, String minimumTerms) {
        boolean eligible() { return reason.isEmpty(); }
    }

    private final String mode, group, mask;
    private final Map<String, Target> targets;
    private final List<Entry> pending = new ArrayList<>();
    private final Map<String,Long> decisions = new LinkedHashMap<>(), categories = new LinkedHashMap<>();
    private long selected, ties, noSelection, unresolved, collapsed, unassessed;
    private final TableWriter keep, audit;

    static int run(String[] args, PrintStream out, PrintStream err) {
        try {
            boolean pick = args.length > 1 && args[1].equals("pick");
            var o = options(args, pick ? VepPick.FLAGS : FLAGS);
            return VariantScoreAnalysis.execute("vep-tools", "select", o, out, err, (dir, manifest, warnings) -> {
                var hashes = new LinkedHashMap<Path,String>();
                for (String key : List.of("input","original","transcripts","lengths")) {
                    if (!key.equals("input") && !o.containsKey(key)) continue;
                    Path p = Path.of(required(o,key));
                    if (Files.notExists(p)) throw new Unavailable("Missing --" + key + " file " + p);
                    if (!Files.isRegularFile(p, LinkOption.NOFOLLOW_LINKS))
                        throw new IOException("Supply a regular file for --" + key);
                    hashes.put(p, hash(p));
                    manifest.put(key + "_file_sha256", hashes.get(p));
                }
                if (pick) VepPick.process(dir,o,manifest,warnings);
                else try (var keep = output(dir,"selected.tsv",HEADER);
                     var audit = output(dir,"audit.tsv",HEADER)) {
                    new VepSelect(o, keep, audit).process(o,manifest,warnings);
                }
                for (var entry : hashes.entrySet())
                    if (!entry.getValue().equals(hash(entry.getKey())))
                        throw new IOException("Selection input changed during analysis");
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". Check vep-tools --help.");
            return 2;
        }
    }

    private VepSelect(Map<String,String> o, TableWriter keep, TableWriter audit) throws IOException {
        this.keep = keep;
        this.audit = audit;
        mode = required(o,"select");
        group = o.getOrDefault("group","allele-gene");
        mask = o.getOrDefault("mask","none");
        if (!POLICIES.contains(mode)) throw new IOException("Unknown transcript selection policy");
        if (mode.equals("worst") != o.containsKey("group") || !Set.of("allele","allele-gene").contains(group))
            throw new IOException("Supply --group allele|allele-gene only and always for worst");
        boolean mapping = mode.equals("mane-canonical") || mode.equals("mapped");
        if (mapping != o.containsKey("transcripts"))
            throw new IOException("Supply --transcripts MAP.tsv only and always for mane-canonical or mapped");
        if (!Set.of("none","six-term","p194","p210").contains(mask))
            throw new IOException("Use --mask six-term, p194 or p210");
        if (mask.startsWith("p") && !mode.equals("mane-canonical"))
            throw new IOException("Use --select mane-canonical with a complete transcript map for " + mask);
        targets = mapping ? readTargets(Path.of(o.get("transcripts")), mode.equals("mapped")) : Map.of();
    }

    private static Map<String,Target> readTargets(Path path, boolean resolved) throws IOException {
        var mane = new HashMap<String,Target>();
        var canonical = new HashMap<String,Target>();
        try (var in = Files.newBufferedReader(path)) {
            if (!"gene\ttranscript\tpriority".equals(in.readLine()))
                throw new IOException("Require the transcript map header gene, transcript, priority separated by tabs");
            int lineNumber = 1;
            for (String line; (line=in.readLine())!=null;) {
                lineNumber++;
                String[] f = line.split("\t",-1);
                if (f.length!=3 || !identifier(f[0]) || !identifier(f[1]))
                    throw new IOException("Invalid transcript map identifiers at line " + lineNumber);
                if (resolved) {
                    if (!f[2].matches("MANE_SELECT|GENCODE_CANONICAL|APPRIS_PRINCIPAL_[1-5]"))
                        throw new IOException("Invalid mapped transcript priority at line " + lineNumber);
                    if (canonical.putIfAbsent(f[0],new Target(f[1],f[2])) != null)
                        throw new IOException("Supply one resolved transcript per gene. Duplicate gene at line " + lineNumber);
                    continue;
                }
                var map = switch (f[2]) {
                    case "MANE_SELECT" -> mane;
                    case "GENCODE_CANONICAL" -> canonical;
                    default -> throw new IOException("Invalid transcript priority at line " + lineNumber);
                };
                var prior = map.putIfAbsent(f[0], new Target(f[1],f[2]));
                if (prior!=null && !prior.transcript.equals(f[1]))
                    throw new IOException("Conflicting " + f[2] + " assignments at line " + lineNumber);
            }
        }
        canonical.putAll(mane);
        if (canonical.isEmpty()) throw new IOException("Empty transcript map");
        return canonical;
    }

    private static boolean identifier(String s) {
        return !s.isBlank() && !s.equals(".") && !s.equals("NA") && s.chars().noneMatch(Character::isWhitespace);
    }

    private void schema(VepVcf.Schema schema) throws IOException {
        var fields = new LinkedHashSet<>(List.of("Gene","Feature_type","Feature","BIOTYPE"));
        if (mode.equals("canonical") || mode.equals("brava")) fields.add("CANONICAL");
        if (mode.equals("mane") || mode.equals("brava")) fields.add("MANE_SELECT");
        if (mask.startsWith("p")) fields.addAll(VepMasks.SCORES);
        fields.removeAll(schema.csqFields());
        if (!fields.isEmpty()) throw new IOException("Request a complete transcript CSQ with " + fields);
    }

    private void accept(VepVcf.Annotation a) throws IOException {
        if (pending.size() >= 100000)
            throw new IOException("Over 100000 CSQ records at input row " + a.row() + ". No selection emitted");
        var f = a.fields();
        String gene = f.get("Gene"), feature = f.get("Feature"), biotype = f.get("BIOTYPE");
        String reason = "", priority = "", minimum = "";
        String groupGene = group.equals("allele") ? "" : gene;
        int rank = 0;
        if (!"Transcript".equals(f.get("Feature_type"))) reason = "NOT_TRANSCRIPT";
        else if (!identifier(gene) || !identifier(feature) || !identifier(biotype)) {
            reason = "INCOMPLETE_TRANSCRIPT";
            unassessed++;
        } else if (!biotype.equals("protein_coding")) reason = "NOT_PROTEIN_CODING";
        else switch (mode) {
            case "mane-canonical", "mapped" -> {
                Target t = targets.get(gene);
                if (t == null) reason = "GENE_NOT_MAPPED";
                else {
                    priority = t.priority;
                    if (!feature.equals(t.transcript)) reason = "NOT_TARGET_TRANSCRIPT";
                }
            }
            case "worst" -> {
                var terms = VepConsequences105.minimumRankTerms(List.of(f.get("Consequence").split("&",-1)));
                minimum = String.join("&",terms);
                rank = VepConsequences105.consequence(terms.get(0)).rank();
                priority = "MINIMUM_RANK";
            }
            default -> {
                boolean mane = !mode.equals("canonical") && identifier(f.get("MANE_SELECT"));
                String canonical = f.getOrDefault("CANONICAL","");
                if (!mode.equals("mane") && !Set.of("YES","","NA",".").contains(canonical))
                    throw new IOException("Invalid CANONICAL flag at input row " + a.row());
                if (mode.equals("brava")) {
                    int period = gene.indexOf('.');
                    if (period >= 0) {
                        groupGene = gene.substring(0,period);
                        if (!identifier(groupGene)) throw new IOException("Missing gene stem at row " + a.row());
                        collapsed++;
                    }
                }
                if (mane) priority = "MANE_SELECT";
                else if (!mode.equals("mane") && canonical.equals("YES")) priority = "CANONICAL";
                else reason = "NO_MATCHING_TAG";
            }
        }
        pending.add(new Entry(a, new Key(a.alleleNumber(), groupGene), reason, priority, rank, minimum));
    }

    private void finish(VepVcf.Variant variant) throws IOException {
        Map<Key,Entry> best = new HashMap<>();
        for (Entry e : pending) {
            if (!e.eligible()) continue;
            Entry old = best.get(e.key);
            if (old == null || e.rank < old.rank ||
                    (mode.equals("brava") && old.priority.equals("CANONICAL") && e.priority.equals("MANE_SELECT")))
                best.put(e.key,e);
        }
        var chosen = new HashSet<Key>();
        var assigned = new BitSet();
        for (Entry e : pending) {
            var a = e.source;
            String decision = e.reason;
            VepMasks.Call call = VepMasks.NONE;
            if (e.eligible()) {
                Entry winner = best.get(e.key);
                if (mode.equals("brava") && winner != e)
                    decision = winner.priority.equals(e.priority) ? "LATER_AT_SAME_PRIORITY" : "MANE_PREFERRED";
                else if (e.rank > winner.rank) decision = "LESS_SEVERE";
                else {
                    decision = "SELECTED";
                    assigned.set(a.alleleNumber());
                    if (!chosen.add(e.key)) ties++;
                    selected++;
                    call = VepMasks.classify(mask, a.fields());
                    if (!call.category().isEmpty()) categories.merge(call.category(),1L,Long::sum);
                    if (call.category().equals("UNRESOLVED")) unresolved++;
                }
            }
            emit(variant, a.alleleNumber(), a.alternate(), e, decision, call);
        }
        var alt = variant.fields().get(4).split(",",-1);
        for (int i=0; i<alt.length; i++) {
            if (!assigned.get(i+1)) noSelection++;
            if (variant.annotationsPerAllele().get(i)==0)
                emit(variant,i+1,alt[i],null,"NO_ANNOTATION",VepMasks.NONE);
        }
        pending.clear();
    }

    private void emit(VepVcf.Variant v, int allele, String alternate, Entry e,
                      String decision, VepMasks.Call call) throws IOException {
        decisions.merge(decision,1L,Long::sum);
        var x = v.fields();
        var f = e==null ? Map.<String,String>of() : e.source.fields();
        Object[] values = {v.row(),x.get(0),x.get(1),x.get(2),x.get(3),allele,alternate,
                e==null ? "" : e.source.index(),f.getOrDefault("Gene",""),f.getOrDefault("Feature",""),
                f.getOrDefault("Consequence",""),e==null ? "" : e.priority,
                e==null || e.rank==0 ? "" : e.rank,e==null ? "" : e.minimumTerms,
                e==null ? "" : e.key.gene,decision,mask,call.category(),call.evidence(),
                e==null ? "" : e.source.rawCsq()};
        audit.printRecord(values);
        if (decision.equals("SELECTED")) keep.printRecord(values);
    }

    private void process(Map<String,String> o, Map<String,Object> manifest, List<String> warnings) throws IOException {
        Path vcf = Path.of(o.get("input"));
        VepVcf.Summary summary = o.containsKey("original")
                ? VepVcf.audit(Path.of(o.get("original")),vcf,LIMITS,this::schema,this::finish,this::accept,g -> {})
                : VepVcf.inspect(vcf,LIMITS,this::schema,this::finish,this::accept,g -> {});
        manifest.put("csq_fields",summary.schema().csqFields());
        manifest.put("vep_headers",summary.schema().vepHeaders());
        manifest.put("original_audited",summary.originalInputAudited());
        manifest.put("variants",summary.variants());
        manifest.put("annotations",summary.annotations());
        manifest.put("unannotated_alleles",summary.unannotatedAlleles());
        manifest.put("alleles_without_selection",noSelection);
        manifest.put("selection",mode);
        manifest.put("group",group);
        manifest.put("transcript_map_genes",targets.size());
        if (mode.equals("worst")) manifest.put("consequence_rank_api",105);
        manifest.put("selected",selected);
        manifest.put("extra_tied_rows",ties);
        manifest.put("decisions",decisions);
        manifest.put("categories",categories);
        if (selected==0) warnings.add("NO MATCHES. Confirm the transcript policy, annotation tags and ID versions before using the empty selection.");
        if (noSelection>0) warnings.add("NO SELECTION for " + noSelection + " alternate alleles. Review audit.tsv. Missing annotations cannot establish absence of an effect.");
        if (unassessed>0) warnings.add("INCOMPLETE TRANSCRIPTS. " + unassessed + " records lack gene, feature or biotype. Restore full annotations before interpretation.");
        if (ties>0) warnings.add("MULTIPLE MATCHES. Retained " + ties + " additional records. Check transcripts and avoid counting an allele twice.");
        if (mode.equals("mane-canonical"))
            warnings.add("TRANSCRIPT MAP. Check completeness and release. A MANE assignment excludes the canonical fallback throughout the gene.");
        if (mode.equals("mapped"))
            warnings.add("RESOLVED MAP. Only the exact mapped gene and transcript qualify. Check genes.tsv for held or missing genes and verify ID versions.");
        if (mode.equals("brava"))
            warnings.add("BRAVA. Uses the first MANE match, then first canonical match per input allele and gene. Grouping removed version suffixes from " + collapsed + " records. Check group_gene and original Gene.");
        if (unresolved>0) warnings.add("UNRESOLVED. Restore missing evidence on " + unresolved + " selected annotations. Do not treat incomplete scores as negative.");
        if (!mask.equals("none"))
            warnings.add("ANNOTATION ONLY. Check study thresholds and data versions before grouping. No frequency, carrier or genotype filters were applied.");
    }
}
