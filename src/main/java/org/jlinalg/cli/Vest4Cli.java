/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.Vest4Table.NA;

final class Vest4Cli {
    static final String HELP="""
            vest4 annotate --input VARIANTS.tsv|VCF[.gz] --dbnsfp SCORE_TABLE[.gz] --build GRCh38|GRCh37 --out NEW
                [--aggregate none|max|mean] [--reference FASTA]
                TSV needs chrom, pos (one-based), ref and alt. Optional fields: id, transcript, protein, aaref, aapos, aaalt.
                Transcript/protein selectors are exact. Use forward genomic alleles. GRCh37 secondary coordinates require a matching indexed FASTA.
                Outputs transcripts.tsv (all matched source slots, raw VEST4_score and variant-level rank) and annotations.tsv (one row per query ALT).
                Missing records remain visible. Only an explicit max or mean aggregates finite transcript scores.
            """+Vest4Benchmarks.HELP+Vest4Original.HELP;

    private Vest4Cli() {}

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Set.of("--help","-h","help").contains(args[0])) {out.print(HELP);return 0;}
        String[] rest=Arrays.copyOfRange(args,1,args.length);
        if (args[0].equals("original")) return Vest4Original.run(rest,out,err);
        if (Set.of("benchmark","severity-odds","evidence").contains(args[0])) return Vest4Benchmarks.run(args[0],rest,out,err);
        try {
            if (!args[0].equals("annotate")) throw new IllegalArgumentException("Unknown VEST4 operation: "+args[0]);
            var options=FollowupSupport.options(rest,Set.of("out","build","input","dbnsfp","aggregate","reference"));
            return VariantScoreAnalysis.execute("VEST4","annotate",options,out,err,
                    (dir,manifest,warnings)->annotate(options,dir,manifest,warnings));
        } catch (Exception ex) {err.println("FAIL2. "+ex.getMessage()+". See vest4 --help.");return 2;}
    }

    private record Select(String tx,String protein,String aaRef,String aaPos,String aaAlt) {
        private static final Select ALL=new Select(NA,NA,NA,NA,NA);
        static Select read(String[] h,String[] f,boolean vcf) throws IOException {
            return vcf?ALL:new Select(selector(h,f,"transcript","Ensembl_transcriptid"),selector(h,f,"protein","Ensembl_proteinid"),
                    selector(h,f,"aaref"),selector(h,f,"aapos"),selector(h,f,"aaalt"));
        }
        private static String selector(String[] h,String[] f,String... names) throws IOException {
            String value=Vest4Table.field(f,BayesDelInputs.column(h,names));
            if (value.contains(";")) throw new IOException("Supply one "+names[0]+" selector per query row");
            return value;
        }
        boolean matches(Vest4Table.Effect e) {
            return accepts(tx,e.transcript()) && accepts(protein,e.protein()) && accepts(aaRef,e.aaRef())
                    && accepts(aaPos,e.aaPos()) && accepts(aaAlt,e.aaAlt());
        }
        private static boolean accepts(String query,String ref) {return query.equals(NA) || query.equals(ref);}
    }
    private static void annotate(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        String build=BayesDelInputs.build(FollowupSupport.required(opts,"build"));
        String aggregation=opts.getOrDefault("aggregate","none");
        if (!Set.of("none","max","mean").contains(aggregation)) throw new IOException("--aggregate must be none, max or mean");
        if (build.equals("GRCh37") && !opts.containsKey("reference"))
            throw new IOException("GRCh37 lookup uses secondary coordinates and requires --reference with matching .fai");
        var filters=new ArrayList<Select>();
        Path path=Path.of(FollowupSupport.required(opts,"input"));
        var input=BayesDelInputs.read(path,build,(h,f,vcf)->filters.add(Select.read(h,f,vcf)));
        Map<String,String> hashes=new TreeMap<>();
        if (opts.containsKey("reference")) BayesDelInputs.reference(Path.of(opts.get("reference")),build,input.sites(),hashes);
        var data=Vest4Table.lookup(FollowupSupport.required(opts,"dbnsfp"),build,input.sites(),hashes,warnings);
        var statuses=new TreeMap<String,Integer>();
        long[] incomplete={0,0};
        try (var detail=VariantScoreAnalysis.output(dir,"transcripts.tsv","query_row","alt_index","id","chrom","pos","ref","alt","source_record",
                "transcript_slot","Ensembl_transcriptid","Ensembl_proteinid","aaref","aapos","aaalt","HGVSp_VEP","VEST4_score","dbNSFP_variant_rankscore");
             var summaries=VariantScoreAnalysis.output(dir,"annotations.tsv","query_row","alt_index","id","chrom","pos","ref","alt","requested_transcript",
                     "requested_protein","requested_aaref","requested_aapos","requested_aaalt","source_records","matched_slots","finite_effects",
                     "aggregation","aggregated_score","source_record_variant_rankscores","status")) {
            for (var query:input.queries()) {
                var key=query.key();
                Select selection=filters.get(query.row()-1);
                String status=write(query,data.get(key),input.sites().get(key).reason,selection,aggregation,detail,summaries,incomplete);
                statuses.merge(status,1,Integer::sum);
            }
        }
        manifest.put("assembly",build);manifest.put("reference_sha256",hashes);manifest.put("aggregation",aggregation);
        manifest.put("status_counts",statuses);manifest.put("query_alleles",input.queries().size());
        if (statuses.keySet().stream().anyMatch(s->!s.equals("scored")))
            warnings.add("Query status counts: "+statuses+". For unscored alleles check assembly, forward alleles, exact transcript/protein IDs and coverage. See annotations.tsv.");
        if (incomplete[0]>0) warnings.add(incomplete[0]+" selected transcript slots lack a score. Missing values are retained in transcripts.tsv and excluded from numeric aggregation.");
        if (incomplete[1]>0) warnings.add(incomplete[1]+" selected slots have no transcript identifier. Their source fields are preserved; unattributed scores are excluded from aggregation.");
    }

    private static String write(BayesDelInputs.Query q,Vest4Table.Site site,String reason,Select filter,String aggregation,
                                VariantScoreAnalysis.TableWriter details,VariantScoreAnalysis.TableWriter summaries,long[] incomplete) throws IOException {
        var k=q.key();
        int matched=0,records=0;
        var ranks=new StringJoiner(";");
        Map<Vest4Table.Effect,Double> values=new LinkedHashMap<>();
        for (var r:site.records) {
            records++;ranks.add(r.rank());
            int index=0;
            for (var slot:r.slots()) {
                index++;
                var e=slot.effect();
                if (!filter.matches(e)) continue;
                matched++;
                details.printRecord(q.row(),q.altIndex(),q.id(),q.chrom(),k.pos(),k.ref(),k.alt(),records,index,
                        e.transcript(),e.protein(),e.aaRef(),e.aaPos(),e.aaAlt(),slot.hgvs(),slot.score(),r.rank());
                if (slot.score().equals(NA)) incomplete[0]++;
                if (e.transcript().equals(NA)) incomplete[1]++;
                if (slot.score().equals(NA) || e.transcript().equals(NA)) continue;
                double score=Double.parseDouble(slot.score());
                Double previous=values.putIfAbsent(e,score);
                if (previous!=null && previous.doubleValue()!=score)
                    throw new IOException("Conflicting VEST4 scores for the same allele and transcript consequence: "+k+" "+e.transcript()+". Check source version and amino-acid fields");
            }
        }
        String result=NA;
        if (!values.isEmpty()) {
            var stats=values.values().stream().mapToDouble(Double::doubleValue).summaryStatistics();
            if (aggregation.equals("max")) result=Double.toString(stats.getMax());
            else if (aggregation.equals("mean")) result=Double.toString(stats.getAverage());
        }
        String status=reason;
        if (status==null) {
            if (!site.positionPresent) status="position_absent";
            else if (!site.refPresent) status="source_ref_mismatch";
            else if (records==0) status="alt_absent";
            else if (matched==0) status="profile_absent";
            else status=values.isEmpty()?"no_attributed_score":"scored";
        }
        summaries.printRecord(q.row(),q.altIndex(),q.id(),q.chrom(),k.pos(),k.ref(),k.alt(),filter.tx(),filter.protein(),
                filter.aaRef(),filter.aaPos(),filter.aaAlt(),records,matched,values.size(),aggregation,result,records==0?NA:ranks.toString(),status);
        return status;
    }
}
