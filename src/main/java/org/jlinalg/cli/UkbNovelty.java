/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import org.apache.commons.csv.CSVRecord;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.options;
import static org.jlinalg.cli.FollowupSupport.required;
import static org.jlinalg.cli.FollowupSupport.textReader;
import static org.jlinalg.cli.VariantScoreAnalysis.output;
import org.jlinalg.cli.VariantScoreAnalysis.TableWriter;

/** Multi-ancestry R047 sentinel and reference comparisons on explicitly supplied snapshots. */
final class UkbNovelty {
    private static final int RADIUS=250_000;
    private static final BigDecimal LIMIT=new BigDecimal("5e-8");
    private static final Pattern CHROM=Pattern.compile("[1-9]|1[0-9]|2[0-2]|X|Y");
    private static final Pattern POS=Pattern.compile("[1-9][0-9]{0,8}");
    private static final Pattern TAB=Pattern.compile("\t",Pattern.LITERAL);
    private static final Set<String> OPTIONS=Set.of("input","out","mapping","efo","catalog","catalog-release",
            "opentargets","ot-release","build","exclude-studies");
    private static final String[] GWAS={"CHR_ID","CHR_POS","SNPS","STUDY ACCESSION","P-VALUE","MAPPED_TRAIT_URI"};
    private static final String[] OT={"chrom","pos","id","study","p","term"};

    static int run(String[] args, PrintStream out, PrintStream err) {
        String mode=args[0];
        var opts=options(Arrays.copyOfRange(args,1,args.length),mode.equals("novelty") ? OPTIONS : Set.of("input","out"));
        return VariantScoreAnalysis.execute("ukb-loci",mode,Map.of("out",required(opts,"out")),out,err,
                (dir,meta,warnings)->{
                    meta.put("study","R047");
                    meta.put("options",opts);
                    switch (mode) {
                        case "meta" -> UkbMetaRegions.run(opts,dir,meta,warnings);
                        case "reported" -> reported(input(opts,"input"),dir,meta,warnings);
                        case "novelty" -> new UkbNovelty().compare(opts,dir,meta,warnings);
                        default -> throw new IOException("Unknown ukb-loci operation");
                    }
                });
    }

    private static String id(String value) throws IOException {
        if (value.isBlank() || value.equals("NA") || !value.equals(value.strip())
                || value.chars().anyMatch(Character::isISOControl))
            throw new IOException("Supply nonempty identifiers without outer whitespace");
        return value;
    }

    private record Lead(String trait,String chrom,int pos,String id) {}
    private static Lead lead(CSVRecord r) throws IOException {
        String chrom=field(r,"chrom"), pos=field(r,"pos");
        if (!CHROM.matcher(chrom).matches() || !POS.matcher(pos).matches())
            throw new IOException("Use chromosomes 1..22, X or Y and positive GRCh38 positions at row "+r.getRecordNumber());
        return new Lead(id(field(r,"trait")),chrom,Integer.parseInt(pos),id(field(r,"id")));
    }

    private static int flag(CSVRecord r,String name) throws IOException {
        return switch(field(r,name)) {
            case "1" -> 1;
            case "0" -> 0;
            default -> throw new IOException("Supply 0 or 1 for "+name+" at row "+r.getRecordNumber());
        };
    }

    private static void reported(Pin pin,Path dir,Map<String,Object> meta,List<String> warnings) throws Exception {
        Set<Lead> seen=new HashSet<>();
        long[] totals=new long[4];
        try (var table=open(pin.path(),"trait","chrom","pos","id","gwas_novel","ot_novel");
             var data=output(dir,"reported.tsv","trait","chrom","pos","id","gwas_novel","ot_novel","novel");
             var counts=output(dir,"summary.tsv","gwas_only","ot_only","both","neither")) {
            for (var r:table) {
                Lead l=lead(r);
                if (!seen.add(l)) throw new IOException("Duplicate published sentinel at row "+r.getRecordNumber());
                int g=flag(r,"gwas_novel"),o=flag(r,"ot_novel");
                totals[2*g+o]++;
                data.printRecord(l.trait,l.chrom,l.pos,l.id,g,o,g*o);
            }
            counts.printRecord(totals[1],totals[2],totals[0],totals[3]);
        }
        if (seen.isEmpty()) throw new IOException("Supply sentinel flags");
        pin.check();
        meta.put("input_sha256",pin.sha256());
        meta.put("sentinels",seen.size());
        warnings.add("Combined supplied flags only. Each 1 means novel in that source. "
                +"The summary counts sources reporting a hit. Use novelty for independent reference matching.");
    }

    private record Mapping(String root,int depth) {
        Mapping nearer(Mapping other) {
            return other.depth<depth || (other.depth==depth && other.root.compareTo(root)<0) ? other : this;
        }
    }
    private static final class Evidence {
        final Lead lead;
        final long[] count=new long[2];
        Evidence(Lead lead) { this.lead=lead; }
    }

    private final Map<String,Map<String,Mapping>> mapping=new HashMap<>();
    private final Map<String,NavigableMap<Integer,List<Evidence>>> index=new HashMap<>();
    private final Map<Lead,Evidence> leads=new LinkedHashMap<>();
    private final Set<String> exclude=new HashSet<>();
    private UkbEfo efo;

    private void prepare(Map<String,Pin> pins) throws IOException {
        efo=UkbEfo.load(pins.get("efo").path());
        try (var table=open(pins.get("input").path(),"trait","chrom","pos","id")) {
            for (var r:table) {
                Lead l=lead(r);
                var e=new Evidence(l);
                if (leads.put(l,e)!=null) throw new IOException("Duplicate sentinel at row "+r.getRecordNumber());
                index.computeIfAbsent(l.chrom,k->new TreeMap<>()).computeIfAbsent(l.pos,k->new ArrayList<>()).add(e);
            }
        }
        if (leads.isEmpty()) throw new IOException("No sentinel rows to check");
        try (var table=open(pins.get("mapping").path(),"trait","term")) {
            Set<List<String>> seen=new HashSet<>();
            for (var r:table) {
                String trait=id(field(r,"trait")),root=UkbEfo.normalize(field(r,"term"));
                if (!seen.add(List.of(trait,root))) throw new IOException("Repeated trait and term in mapping");
                var matches=mapping.computeIfAbsent(trait,k->new TreeMap<>());
                efo.descendants(root).forEach((term,d)->matches.merge(term,new Mapping(root,d),Mapping::nearer));
            }
        }
        for (Lead l:leads.keySet()) if (!mapping.containsKey(l.trait))
            throw new IOException("Supply at least one live EFO mapping for each sentinel trait");
        if (pins.containsKey("exclude-studies")) {
            try (var table=open(pins.get("exclude-studies").path(),"study")) {
                for (var r:table) exclude.add(id(field(r,"study")));
            }
            if (exclude.isEmpty()) throw new IOException("Empty study exclusion list");
        }
    }

    private static int[] columns(String[] header,String[] required) throws IOException {
        var names=Arrays.asList(header);
        if (new HashSet<>(names).size()!=names.size()) throw new IOException("Duplicate reference column");
        int[] result=new int[required.length];
        for (int i=0;i<required.length;i++) {
            result[i]=names.indexOf(required[i]);
            if (result[i]<0) throw new IOException("Missing reference column "+required[i]);
        }
        return result;
    }

    private void reference(Pin file,boolean gwas,TableWriter matches,TableWriter skipped,
                           TableWriter summary,List<String> warnings) throws IOException {
        String source=gwas ? "GWAS" : "OT";
        long rows=0,invalid=0,excluded=0,unknownTerms=0,nonsignificant=0,valid=0,hits=0,zero=0;
        try (var reader=textReader(file.path())) {
            String[] header=TAB.split(reader.readLine(),-1);
            var col=columns(header,gwas ? GWAS : OT);
            for (String line;(line=reader.readLine())!=null;) {
                rows++;
                String[] row=TAB.split(line,-1);
                if (row.length!=header.length)
                    throw new IOException("Inconsistent "+source+" field count at data row "+rows);
                String chrom=row[col[0]], pos=row[col[1]], hit=row[col[2]],study=row[col[3]],
                        p=row[col[4]],terms=row[col[5]];
                if (exclude.contains(study)) { excluded++; continue; }
                if (!CHROM.matcher(chrom).matches() || !POS.matcher(pos).matches() ||
                        hit.isBlank() || study.isBlank() || hit.equals("NA") || study.equals("NA")) {
                    if (!gwas) throw new IOException("Invalid Open Targets hit at data row "+rows);
                    invalid++;
                    skipped.printRecord(source,rows,"MISSING_ID_OR_AMBIGUOUS_LOCATION");
                    continue;
                }
                BigDecimal prob;
                try {
                    prob=new BigDecimal(p);
                    if (prob.signum()<0 || prob.compareTo(BigDecimal.ONE)>0) throw new NumberFormatException();
                } catch (NumberFormatException bad) {
                    throw new IOException("Invalid "+source+" probability at data row "+rows);
                }
                if (prob.compareTo(LIMIT)>0) { nonsignificant++; continue; }
                if (prob.signum()==0) zero++;
                int site=Integer.parseInt(pos);
                var chr=index.get(chrom);
                Set<String> live=new LinkedHashSet<>();
                for (String token:terms.split(",",-1)) {
                    String term;
                    try { term=UkbEfo.normalize(token.strip()); }
                    catch (IOException bad) { term=null; }
                    if (term==null || !efo.live(term)) {
                        unknownTerms++;
                        skipped.printRecord(source,rows,"UNRESOLVED_TERM");
                    } else live.add(term);
                }
                if (live.isEmpty()) continue;
                valid++;
                if (chr==null) continue;
                for (var bucket:chr.subMap(site-RADIUS,true,site+RADIUS,true).values()) {
                    for (var e:bucket) for (String term:live) {
                        var l=e.lead;
                        var m=mapping.get(l.trait).get(term);
                        if (m==null) continue;
                        matches.printRecord(l.trait,l.chrom,l.pos,l.id,source,study,hit,site,p,term,m.root,m.depth,
                                Math.abs(site-l.pos));
                        e.count[gwas ? 0 : 1]++;
                        hits++;
                    }
                }
            }
        }
        if (rows==0) throw new IOException("No "+source+" reference associations");
        summary.printRecord(source,rows,excluded,invalid,nonsignificant,unknownTerms,valid,zero,hits);
        if (invalid+unknownTerms>0) warnings.add(source+" skipped "+invalid+" rows and "+unknownTerms
                +" unresolved term occurrences. Review skipped.tsv, coordinates and the EFO release.");
        if (valid==0) warnings.add("NO_RESULT. No eligible "+source+" associations. Check the snapshot and filters.");
        if (zero>0) warnings.add(source+" includes "+zero+" zero P values. Verify the source precision.");
    }

    private void compare(Map<String,String> opts,Path dir,Map<String,Object> meta,List<String> warnings)
            throws Exception {
        if (!required(opts,"build").equals("GRCh38")) throw new IOException("Harmonize all references to GRCh38 first");
        id(required(opts,"catalog-release"));
        id(required(opts,"ot-release"));
        var pins=new LinkedHashMap<String,Pin>();
        for (String key:List.of("input","mapping","catalog","opentargets","efo","exclude-studies")) {
            if (key.equals("exclude-studies") && !opts.containsKey(key)) continue;
            var p=input(opts,key);
            pins.put(key,p);
            meta.put(key+"_sha256",p.sha256());
        }
        prepare(pins);
        meta.put("ontology_release",efo.version());
        meta.put("live_terms",efo.liveTerms());
        meta.put("named_parent_edges",efo.edges());
        meta.put("sentinels",leads.size());
        warnings.add("NO_MATCH_IN_INPUTS cannot establish novelty. Verify coverage, dates, trait mappings and build. "
                +"Use comparable historical releases and exclude the tested study. Source rows may overlap.");
        if (exclude.isEmpty()) warnings.add("No study exclusions supplied. Use --exclude-studies to avoid self-matches.");
        warnings.add("Only named live is_a paths in "+efo.version()+" are used. Check term replacements separately. "
                +"The significance threshold for both references is P <= 5e-8.");
        try (var matches=output(dir,"matches.tsv","trait","chrom","pos","id","source","study","hit_id",
                     "hit_pos","p","term","root","depth","distance");
             var skipped=output(dir,"skipped.tsv","source","data_row","reason");
             var summary=output(dir,"summary.tsv","source","rows","excluded_study","invalid_rows","nonsignificant",
                     "unknown_terms","eligible_rows","zero_p","matches");
             var result=output(dir,"novelty.tsv","trait","chrom","pos","id","gwas_hits","ot_hits","status")) {
            reference(pins.get("catalog"),true,matches,skipped,summary,warnings);
            reference(pins.get("opentargets"),false,matches,skipped,summary,warnings);
            for (var e:leads.values()) {
                var l=e.lead;
                result.printRecord(l.trait,l.chrom,l.pos,l.id,e.count[0],e.count[1],
                        e.count[0]+e.count[1]>0 ? "REPORTED" : "NO_MATCH_IN_INPUTS");
            }
        }
        for (Pin pin:pins.values()) pin.check();
    }
}
