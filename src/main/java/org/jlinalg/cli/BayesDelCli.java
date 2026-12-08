/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.*;
import java.nio.file.*;
import java.util.*;

final class BayesDelCli {
    static final String HELP = """
            bayesdel annotate --input VARIANTS[.gz] --build GRCh37|GRCh38 --out NEW_DIRECTORY
                --model both|addAF|noAF (default both), with one source:
                  --add-af TABLE --no-af TABLE   author tables, plain or gzip, optional {chrom} filename template;
                    legacy tables use GRCh37; the author also released a GRCh38 noAF table.
                  --dbnsfp FILE   GRCh38 primary coordinates, both raw score fields and optional rankscore/pred
                  --tracks DIRECTORY --reference GRCh37.fa   UCSC hg19 allele-specific BigWigs and indexed FASTA
                TSV: chrom, pos (one-based), ref, alt, optional id. Standard VCF is also accepted.
                Forward-reference alleles only. Each alternate is reported separately in annotations.tsv.
            """ + BayesDelBenchmark.HELP + BayesDelOriginal.HELP;
    private BayesDelCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || List.of("--help","-h","help").contains(args[0])) { out.print(HELP); return 0; }
        String[] rest=Arrays.copyOfRange(args,1,args.length);
        if (Set.of("benchmark","severity-odds","evidence").contains(args[0])) return BayesDelBenchmark.run(args[0],rest,out,err);
        if (args[0].equals("original")) return BayesDelOriginal.run(rest,out,err);
        try {
            if (!args[0].equals("annotate")) throw new IllegalArgumentException("Unknown BayesDel operation: "+args[0]);
            var opts=FollowupSupport.options(rest,Set.of("input","build","model","out","add-af","no-af","tracks","reference","dbnsfp"));
            int[] code={0};
            FollowupSupport.transaction(opts,"bayesdel annotate",(dir,manifest)->{
                List<String> warnings=new ArrayList<>();
                try { annotate(opts,dir,manifest,warnings); }
                catch (NoSuchFileException e) {
                    code[0]=3;warnings.add("SKIP3. Required file unavailable: "+e.getMessage()+". Restore the input and requested score files, or select an available model, then rerun in a fresh directory.");
                } catch (Exception e) {
                    code[0]=2;warnings.add("FAIL2. "+e.getMessage()+" Check the source, assembly, and forward alleles, then rerun in a fresh directory.");
                } finally { if (code[0]!=0) Files.deleteIfExists(dir.resolve("annotations.tsv")); }
                String status=code[0]==2?"failed":code[0]==3?"skipped":warnings.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("analysis_status",status);manifest.put("warnings",warnings);
                Files.writeString(dir.resolve("analysis-status.json"),new Gson().toJson(Map.of("status",status,"exit_code",code[0]))+"\n");
                if (!warnings.isEmpty()) Files.writeString(dir.resolve("WARNINGS.md"),String.join("\n\n",warnings)+"\n");
            });
            Path dest=Path.of(opts.get("out"));
            if (Files.exists(dest.resolve("WARNINGS.md"))) err.print(Files.readString(dest.resolve("WARNINGS.md")));
            if (code[0]==0) out.println("Wrote allele-specific BayesDel annotations to "+dest);
            return code[0];
        } catch (Exception e) {err.println("FAIL2. "+e.getMessage()+". See bayesdel --help.");return 2;}
    }
    private static void annotate(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        String build=BayesDelInputs.build(FollowupSupport.required(opts,"build"));
        String model=opts.getOrDefault("model","both");
        boolean add=!model.equals("noAF"), no=!model.equals("addAF");
        if (!Set.of("both","addAF","noAF").contains(model)) throw new IOException("--model must be both, addAF or noAF.");
        boolean author=opts.containsKey("add-af") || opts.containsKey("no-af");
        boolean tracks=opts.containsKey("tracks"), db=opts.containsKey("dbnsfp");
        if ((author?1:0)+(tracks?1:0)+(db?1:0)!=1) throw new IOException("Choose author score table(s), --dbnsfp, or --tracks.");
        if (author && (add!=opts.containsKey("add-af") || no!=opts.containsKey("no-af")))
            throw new IOException("Supply exactly the author table(s) requested by --model.");
        if (tracks && !build.equals("GRCh37")) throw new IOException("UCSC BayesDel tracks use hg19/GRCh37.");
        if (db && !build.equals("GRCh38")) throw new IOException("dbNSFP primary #chr/pos(1-based) fields use GRCh38. Supply GRCh38 queries or author GRCh37 scores.");
        if (author && build.equals("GRCh38")) {
            if (add) throw new IOException("The author GRCh38 release covers noAF. Select --model noAF or use GRCh38 dbNSFP for either model.");
            String source=Path.of(opts.get("no-af")).getFileName().toString().toLowerCase(Locale.ROOT);
            if (source.startsWith("bayesdel_170824_noaf_chr")) throw new IOException("Legacy chromosome-split author scores use GRCh37.");
            if (!source.contains("grch38") && !source.contains("hg38"))
                warnings.add("The author table filename does not name an assembly. This run uses your declared GRCh38. Confirm it against the downloaded release.");
        }
        var input=BayesDelInputs.read(Path.of(FollowupSupport.required(opts,"input")),build);
        Map<String,String> hashes=new TreeMap<>();
        if (tracks && !opts.containsKey("reference")) throw new IOException("The UCSC tracks lack a REF column. Supply --reference with its .fai.");
        if (opts.containsKey("reference")) BayesDelInputs.reference(Path.of(opts.get("reference")),build,input.sites(),hashes);
        if (tracks) BayesDelSources.tracks(Path.of(opts.get("tracks")),input.sites(),add,no,hashes);
        else if (db) BayesDelSources.tables(opts.get("dbnsfp"),build,input.sites(),true,add,no,hashes);
        else {
            if (add) BayesDelSources.tables(opts.get("add-af"),build,input.sites(),false,true,false,hashes);
            if (no) BayesDelSources.tables(opts.get("no-af"),build,input.sites(),false,false,true,hashes);
        }
        var counts=new TreeMap<String,Long>();
        long scored=0;
        try (var out=Files.newBufferedWriter(dir.resolve("annotations.tsv"))) {
            out.write("query_row\talt_index\tid\tchrom\tpos\tref\talt\taddAF\tnoAF\taddAF_status\tnoAF_status\taddAF_rankscore\tnoAF_rankscore\taddAF_pred\tnoAF_pred\n");
            for (var q:input.queries()) {
                var k=q.key();
                var h=input.sites().get(k);
                String a=add?h.status(0):"not_requested",n=no?h.status(1):"not_requested";
                if (a.equals("scored") || n.equals("scored")) scored++;
                if (add) counts.merge("addAF."+a,1L,Long::sum);
                if (no) counts.merge("noAF."+n,1L,Long::sum);
                out.write(String.join("\t",Integer.toString(q.row()),Integer.toString(q.altIndex()),q.id(),q.chrom(),Integer.toString(k.pos()),
                        k.ref(),k.alt(),h.score[0],h.score[1],a,n,h.rank[0],h.rank[1],h.pred[0],h.pred[1])+"\n");
            }
        }
        manifest.put("reference_build",build);manifest.put("requested_model",model);
        manifest.put("source_type",tracks?"UCSC alternate-base BigWig":db?"dbNSFP primary coordinates":"author precomputed scores");
        manifest.put("score_reference_sha256",hashes);manifest.put("input_alleles",input.queries().size());
        manifest.put("alleles_with_at_least_one_score",scored);manifest.put("model_status_counts",counts);
        var issues=new LinkedHashMap<>(counts);issues.keySet().removeIf(s->s.endsWith(".scored"));
        if (!issues.isEmpty()) warnings.add("Unscored allele/model results: "+issues+". Check assembly, forward REF/ALT and source coverage. "
                +"Unsupported alleles and uncovered bases cannot be assigned a score. NA denotes missing. Inspect annotations.tsv for the affected alleles.");
        if (scored==0) warnings.add("No allele matched a numerical score. Confirm your source covers the query positions and alleles before using the output.");
    }
}
