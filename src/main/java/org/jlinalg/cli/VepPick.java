/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import org.jlinalg.genetics.VepPickOrder;
import org.jlinalg.genetics.VepVcf;
import org.jlinalg.genetics.VepVcf.Annotation;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Native selection from supplied VEP overlap evidence, one complete VCF row at a time. */
final class VepPick {
    static final String HELP = """
        vep-tools --select pick --release 87|101|105|106|107|108|109|111|115
          --input FULL.vcf[.gz] --out NEW [--original INPUT.vcf]
          [--group variant|allele|gene|allele-gene] [--pick-order canonical,appris,tsl,rank]
          [--lengths MAP.tsv] [--cache-source ensembl|refseq] [--coding-only yes]
          Uses the release default order unless replaced. Default group variant covers all alternates.
          Include all original CSQ entries with ALLELE_NUM in original selection order.
          For length ties supply effective nucleotide lengths in PICK_LENGTH or a Feature/PICK_LENGTH TSV.
          Read WARNINGS.md and audit.tsv. See docs/literature/vep-pick.md for limitations.
        """;
    static final Set<String> FLAGS = Set.of("select","input","out","original","release","group",
            "pick-order","lengths","cache-source","coding-only");
    private static final Pattern VERSION = Pattern.compile("^##VEP=\"?v?(\\d+)(?=[. \"-]|$)");
    private static final Pattern RSID = Pattern.compile("rs[0-9]+");
    private static final String[] HEADER = {"input_row","CHROM","POS","ID","REF","allele_number","ALT",
            "annotation_index","Gene","Feature_type","Feature","BIOTYPE","Consequence","minimum_rank",
            "decision","criterion","winner_index","final_ties","variant_label","label_source","raw_CSQ"};
    private record Key(int allele, String gene) {}
    private record Result(String decision,String criterion,int winner,int ties) {}
    private record Label(String value,String source) {}
    private final VepPickOrder picker;
    private final String group, source;
    private final boolean byAllele, byGene, codingOnly;
    private final Map<String,Integer> lengths = new HashMap<>();
    private final List<Annotation> pending = new ArrayList<>();
    private final TableWriter keep, audit;
    private final Map<String,Long> criteria = new TreeMap<>();
    private long selected, noPick, ties, passed, ambiguous, omitted, missingLookup;

    private VepPick(Map<String,String> o, TableWriter keep, TableWriter audit) throws IOException {
        this.keep = keep;
        this.audit = audit;
        picker = new VepPickOrder(Integer.parseInt(FollowupSupport.required(o,"release")),o.get("pick-order"));
        group = o.getOrDefault("group","variant");
        if (!Set.of("variant","allele","gene","allele-gene").contains(group))
            throw new IOException("Choose --group variant, allele, gene or allele-gene");
        byAllele = group.startsWith("allele");
        byGene = group.endsWith("gene");
        source = o.getOrDefault("cache-source","");
        if (!Set.of("","ensembl","refseq").contains(source))
            throw new IOException("Use --cache-source ensembl or refseq only for a single known source");
        codingOnly = switch (o.getOrDefault("coding-only","no")) {
            case "yes" -> true;
            case "no" -> false;
            default -> throw new IOException("Choose --coding-only yes or no");
        };
        if (o.containsKey("lengths")) {
            if (!picker.criteria().contains("length")) throw new IOException("Include length in --pick-order to use --lengths");
            try (var input = Files.newBufferedReader(Path.of(o.get("lengths")))) {
                if (!"Feature\tPICK_LENGTH".equals(input.readLine()))
                    throw new IOException("Use a tab-separated Feature and PICK_LENGTH header");
                long bytes = 0;
                for (String line; (line=input.readLine())!=null;) {
                    String[] f = line.split("\t",-1);
                    bytes += 192L + 2L*line.length();
                    if (bytes > Runtime.getRuntime().maxMemory()/3)
                        throw new IOException("Reduce the transcript length table or increase the Java heap");
                    if (f.length!=2 || !id(f[0]) || lengths.putIfAbsent(f[0],positive(f[1]))!=null)
                        throw new IOException("Check the unique transcript IDs and lengths at line " + (lengths.size()+2));
                }
                if (lengths.isEmpty()) throw new IOException("Empty --lengths table");
            }
        }
    }

    private static boolean id(String s) {
        return !s.isBlank() && !Set.of(".","-","NA").contains(s) && s.chars().noneMatch(Character::isWhitespace);
    }

    private static int positive(String value) throws IOException {
        if (!value.matches("[1-9][0-9]{0,8}")) throw new IOException("Supply a positive nucleotide PICK_LENGTH");
        return Integer.parseInt(value);
    }

    private void schema(VepVcf.Schema s) throws IOException {
        for (String key : List.of("Feature","Gene","Feature_type","BIOTYPE"))
            if (!s.csqFields().contains(key)) throw new Unavailable("Supply " + key + " in the CSQ schema");
        for (String header : s.vepHeaders()) {
            var match = VERSION.matcher(header);
            if (!match.find() || Integer.parseInt(match.group(1))!=picker.release())
                throw new IOException("Check --release against the ##VEP header");
        }
    }

    private VepPickOrder.Candidate candidate(Annotation a) throws IOException {
        var fields = a.fields();
        String name = fields.get("Feature");
        int length = lengths.getOrDefault(name,0);
        String value = fields.getOrDefault("PICK_LENGTH","");
        if (!value.isEmpty() && !value.equals(".")) {
            int n = positive(value);
            if (length!=0 && length!=n) throw new IOException("Conflicting PICK_LENGTH for " + name);
            length = n;
        }
        String cache = fields.getOrDefault("SOURCE","");
        if (cache.equals("-") || cache.equals(".")) cache = "";
        if (!source.isEmpty()) {
            if (!cache.isEmpty() && !cache.equalsIgnoreCase(source))
                throw new IOException("Conflicting --cache-source and CSQ SOURCE at row " + a.row());
            cache = source;
        }
        return new VepPickOrder.Candidate(fields,length,cache);
    }

    private void accept(Annotation a) throws IOException {
        if (pending.size()>=100000) throw new IOException("Over 100000 CSQ entries at row " + a.row());
        var f = a.fields();
        if (f.get("Feature_type").equals("Transcript")) {
            if (!id(f.get("Feature")) || (byGene && !id(f.get("Gene"))))
                throw new IOException("Check transcript and grouping gene IDs at row " + a.row());
            if (codingOnly && !id(f.get("BIOTYPE"))) throw new Unavailable("Supply BIOTYPE at row " + a.row());
        } else if (!Set.of("RegulatoryFeature","MotifFeature","Intergenic","").contains(f.get("Feature_type"))
                || (f.get("Feature_type").isEmpty() && !f.get("Consequence").equals("intergenic_variant"))) {
            throw new IOException("Check unsupported or missing Feature_type at row " + a.row());
        }
        pending.add(a);
    }

    private void finish(VepVcf.Variant variant) throws IOException {
        var groups = new LinkedHashMap<Key,List<Integer>>();
        var results = new Result[pending.size()];
        for (int i=0;i<pending.size();i++) {
            var a = pending.get(i);
            var f = a.fields();
            boolean tx = f.get("Feature_type").equals("Transcript");
            if (codingOnly && !(tx && f.get("BIOTYPE").equals("protein_coding"))) {
                results[i] = new Result("EXCLUDED","CODING_FILTER",0,0);
                omitted++;
            } else if (byGene && !tx) {
                // Upstream per-gene modes keep every non-transcript overlap.
                results[i] = new Result("SELECTED","PASSTHROUGH",a.index(),1);
                passed++;
            } else {
                var key = new Key(byAllele ? a.alleleNumber() : 0,byGene ? f.get("Gene") : "");
                groups.computeIfAbsent(key,k -> new ArrayList<>()).add(i);
            }
        }
        for (var indices : groups.values()) {
            var records = new ArrayList<VepPickOrder.Candidate>(indices.size());
            for (int i : indices) records.add(candidate(pending.get(i)));
            List<VepPickOrder.Decision> picks;
            try {
                picks = picker.select(records);
            } catch (VepPickOrder.MissingEvidence ex) {
                throw new Unavailable(ex.getMessage() + " at input row " + variant.row());
            }
            if (picks.get(0).ties()>1) ties++;
            for (int j=0;j<indices.size();j++) {
                var pick = picks.get(j);
                int winner = pending.get(indices.get(pick.winner())).index();
                results[indices.get(j)] = new Result(pick.selected() ? "SELECTED" : "DROPPED",
                        pick.criterion(),winner,pick.ties());
            }
        }
        var assigned = new BitSet();
        for (int i=0;i<pending.size();i++) {
            Annotation a = pending.get(i);
            Result result = results[i];
            boolean selectedHere = result.decision().equals("SELECTED");
            var f = a.fields();
            var x = variant.fields();
            Label label = label(x,a);
            if (selectedHere) {
                assigned.set(a.alleleNumber());
                selected++;
                criteria.merge(result.criterion(),1L,Long::sum);
                if (label.source().equals("AMBIGUOUS")) ambiguous++;
                if (label.source().equals("NO_LOOKUP")) missingLookup++;
            }
            String consequence = f.get("Consequence");
            Object[] row = {variant.row(),x.get(0),x.get(1),x.get(2),x.get(3),a.alleleNumber(),a.alternate(),
                    a.index(),f.get("Gene"),f.get("Feature_type"),f.get("Feature"),f.get("BIOTYPE"),consequence,
                    picker.criteria().contains("rank") ? picker.rank(consequence) : "",
                    result.decision(),result.criterion(),result.winner()==0 ? "" : result.winner(),result.ties(),
                    label.value(),label.source(),a.rawCsq()};
            audit.printRecord(row);
            if (selectedHere) keep.printRecord(row);
        }
        String[] alts = variant.fields().get(4).split(",",-1);
        var x = variant.fields();
        for (int i=0;i<alts.length;i++) {
            if (!assigned.get(i+1)) noPick++;
            if (variant.annotationsPerAllele().get(i)==0)
                audit.printRecord(variant.row(),x.get(0),x.get(1),x.get(2),x.get(3),i+1,alts[i],
                        "","","","","","","","NO_ANNOTATION","","","","","","");
        }
        pending.clear();
    }

    private static Label label(List<String> row, Annotation a) {
        String known = a.fields().get("Existing_variation");
        if (known == null) return new Label("","NO_LOOKUP");
        String found = "";
        for (String token : known.split("&",-1)) {
            if (!RSID.matcher(token).matches()) continue;
            if (!found.isEmpty() && !found.equals(token)) return new Label("","AMBIGUOUS");
            found = token;
        }
        if (!found.isEmpty()) return new Label(found,"RSID");
        return new Label(String.join(":",row.get(0),row.get(1),row.get(3),a.alternate()),"COORDINATES");
    }

    static void process(Path dir, Map<String,String> o, Map<String,Object> manifest,
                        List<String> warnings) throws IOException {
        try (var keep = output(dir,"selected.tsv",HEADER);
             var audit = output(dir,"audit.tsv",HEADER)) {
            new VepPick(o,keep,audit).run(o,manifest,warnings);
        }
    }

    private void run(Map<String,String> o, Map<String,Object> manifest, List<String> warnings) throws IOException {
        manifest.put("selection","pick");
        manifest.put("group",group);
        manifest.put("release",picker.release());
        manifest.put("pick_order",picker.criteria());
        manifest.put("length_map_entries",lengths.size());
        manifest.put("cache_source",source);
        manifest.put("coding_only",codingOnly);
        Path vcf = Path.of(o.get("input"));
        var summary = o.containsKey("original")
                ? VepVcf.audit(Path.of(o.get("original")),vcf,VepSelect.LIMITS,this::schema,this::finish,this::accept,g -> {})
                : VepVcf.inspect(vcf,VepSelect.LIMITS,this::schema,this::finish,this::accept,g -> {});
        manifest.put("original_audited",summary.originalInputAudited());
        manifest.put("vep_headers",summary.schema().vepHeaders());
        manifest.put("csq_fields",summary.schema().csqFields());
        manifest.put("variants",summary.variants());
        manifest.put("annotations",summary.annotations());
        manifest.put("unannotated_alleles",summary.unannotatedAlleles());
        manifest.put("alleles_without_selection",noPick);
        manifest.put("selected",selected);
        manifest.put("coding_filter_excluded",omitted);
        manifest.put("passed_non_transcripts",passed);
        manifest.put("groups_tied_at_end",ties);
        manifest.put("winning_criteria",criteria);
        manifest.put("ambiguous_selected_rsids",ambiguous);
        manifest.put("selected_without_lookup",missingLookup);
        warnings.add("Check release, original CSQ completeness, order and allele numbers. Picking cannot recover omitted "
                + "alternatives. A selected annotation alone does not establish a functional effect.");
        if (summary.schema().vepHeaders().isEmpty())
            warnings.add("No ##VEP version header. Verify --release against the annotation provenance.");
        if (selected==0) warnings.add("NO PICKS. Review the input, coding filter and unannotated alleles.");
        if (ties>0) warnings.add("INPUT ORDER decided " + ties + " tied groups. Confirm the incoming overlap order.");
        if (noPick>0) warnings.add("NO PICK for " + noPick + " alternate alleles. Review grouping and audit.tsv.");
        if (passed>0) warnings.add("Gene grouping retained " + passed + " non-transcript entries outside the competition.");
        if (missingLookup>0 || ambiguous>0)
            warnings.add("UNRESOLVED IDs. Missing Existing_variation columns for " + missingLookup +
                    " selected rows and multiple rsIDs for " + ambiguous + ". Verify the original lookup before joining.");
    }
}
