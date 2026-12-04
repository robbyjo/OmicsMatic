/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;

final class PopscleCli {
    private static final String REV="7b141e3033d5739e474cf3a7eab000504852ed8f";
    private static final String INSTALL="Install the pinned release with python3.12 tools/literature/install_popscle.py --home DIR, then select --home DIR. See docs/popscle.md.";
    private static final String HELP="""
        popscle --method pileup --bam ALIGNMENTS.bam --sites SITES.vcf.gz --home DIR --out NEW
        popscle --method demuxlet (--bam FILE | --pileup PREFIX) --genotypes DONORS.vcf.gz --home DIR --out NEW
          [--profile default|P187|P192 --field GT|GP|PL --sample-list FILE --min-mac N --min-callrate F]
        popscle --method freemuxlet (--bam FILE --sites SITES.vcf.gz | --pileup PREFIX) --n-donors N --home DIR --out NEW
          [--seed N --doublet-prior F]
        Read processing accepts --min-mq N --min-bq N --cap-bq N --tag-group CB --tag-umi UB.
        Select cells with --barcodes FILE or --rna-umis TSV [--min-rna-umis N].
        popscle --method singlets --input FILE.best|FILE.clust1.samples.gz --out NEW
        Exit 3 skips an unavailable runtime. Inspect WARNINGS.md for required actions.
        """;
    private static final Set<String> OPTIONS=Set.of("method","out","home","input","bam","sites","genotypes","pileup","field","sample-list",
        "min-mac","min-callrate","profile","barcodes","rna-umis","min-rna-umis","min-mq","min-bq","cap-bq","tag-group","tag-umi",
        "n-donors","seed","doublet-prior");
    private final Map<String,String> o;
    private final Path dir,work;
    private final Map<String,Object> manifest;
    private final Map<Path,String> hashes=new LinkedHashMap<>();
    private final List<String> warnings=new ArrayList<>();
    private Path exe,selection;
    private Set<String> barcodes;
    private PopscleCli(Map<String,String> o,Path dir,Map<String,Object> manifest) throws IOException {
        this.o=o;this.dir=dir;this.manifest=manifest;this.work=Files.createDirectory(dir.resolve("work"));
    }
    static int run(String[] args,PrintStream stdout,PrintStream stderr) {
        if(Arrays.asList(args).contains("--help")) {stdout.print(HELP);return 0;}
        try {
            Map<String,String> o=options(args,OPTIONS);String method=required(o,"method");
            if(!Set.of("singlets","pileup","demuxlet","freemuxlet").contains(method)) throw new IOException("Unknown popscle method "+method);
            int[] status={0};
            externalTransaction(o,"popscle-"+method,(dir,manifest)->{
                var job=new PopscleCli(o,dir,manifest);
                try {
                    job.execute(method);
                    RegenieRuntime.verify(job.hashes);
                    Map<String,String> inputs=new TreeMap<>();job.hashes.forEach((p,h)->inputs.put(p.toString(),h));
                    manifest.put("input_sha256",inputs);
                    if(!job.warnings.isEmpty()) {
                        Files.write(dir.resolve("WARNINGS.md"),job.warnings);
                        stderr.println("POPSCLE WARNING. "+String.join(" ",job.warnings));
                    }
                    manifest.put("analysis_status",job.warnings.isEmpty()?"completed":"completed-with-warnings");
                    Files.move(job.work,dir.resolve("results"));
                } catch(Exception failure) {
                    try(var paths=Files.walk(job.work)) {
                        for(Path p:paths.sorted(Comparator.reverseOrder()).toList()) Files.delete(p);
                    }
                    boolean skipped=failure instanceof Unavailable;
                    status[0]=skipped?3:2;
                    String msg=(skipped?"SKIPPED ANALYSIS. ":"POPSCLE FAILED. ")+failure.getMessage()+" Inspect the stage logs and retry in a new output directory.";
                    manifest.put("analysis_status",skipped?"skipped-dependency-unavailable":"failed");
                    Files.writeString(dir.resolve("WARNINGS.md"),msg+"\n");stderr.println(msg);
                }
            });
            return status[0];
        } catch(Exception ex) {stderr.println("POPSCLE FAILED. "+ex.getMessage());return 2;}
    }
    private static final class Unavailable extends IOException {
        private static final long serialVersionUID=1L;
        Unavailable(String s){super(s);}
    }
    private Path track(Path p) throws IOException {
        Path file=p.toRealPath();
        if(!Files.isRegularFile(file)) throw new IOException("Expected a regular file: "+file);
        hashes.put(file,hash(file));return file;
    }
    private Path input(String key) throws IOException {return track(Path.of(required(o,key)));}
    private void runtime() throws IOException,InterruptedException {
        Path home=Path.of(o.getOrDefault("home",".")).toAbsolutePath();
        try {
            exe=track(home.resolve("popscle"));
            Properties props=new Properties();
            try(var reader=Files.newBufferedReader(track(home.resolve("runtime.properties")))) {props.load(reader);}
            if(!Files.isExecutable(exe) || !REV.equals(props.getProperty("source_revision")) || !"1.9".equals(props.getProperty("htslib"))
                || !hashes.get(exe).equals(props.getProperty("binary_sha256"))) throw new IOException("Runtime identity differs");
            Path log=dir.resolve("runtime.log");
            Process probe=new ProcessBuilder(exe.toString()).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
            int status;
            try {status=probe.waitFor();} catch(InterruptedException ex) {probe.destroyForcibly();Thread.currentThread().interrupt();throw ex;}
            if(status!=1 || !Files.readString(log).contains("dsc-pileup")) throw new IOException("popscle startup check failed. Inspect runtime.log and shared library availability.");
        } catch(IOException ex) {throw new Unavailable(INSTALL+" "+ex.getMessage());}
        manifest.put("source_revision",REV);
    }
    private void forbid(String... keys) throws IOException {
        for(String key:keys) if(o.containsKey(key)) throw new IOException("--"+key+" does not apply to this operation");
    }
    private void execute(String method) throws Exception {
        if(method.equals("singlets")) {
            if(!Set.of("method","input","out").containsAll(o.keySet())) throw new IOException("singlets accepts only --input and --out");
            emit(input("input"),null);
            return;
        }
        runtime();forbid("input");
        String profile=o.getOrDefault("profile","default").toUpperCase(Locale.ROOT);
        boolean ref=method.equals("demuxlet"),pile=method.equals("pileup");
        if(!Set.of("DEFAULT","P187","P192").contains(profile)) throw new IOException("Unknown study profile");
        if(!ref) forbid("profile","field","genotypes","sample-list","min-mac","min-callrate");
        if(ref || pile) forbid("seed","n-donors");
        if(pile) forbid("doublet-prior","pileup");
        if(ref) forbid("sites");
        if(o.containsKey("bam")==o.containsKey("pileup")) throw new IOException("Supply exactly one of --bam and --pileup");
        int mq=integer(o,"min-mq",profile.equals("DEFAULT")?20:30,0,255);
        int bq=integer(o,"min-bq",profile.equals("P187")?20:13,0,93);
        int cap=integer(o,"cap-bq",pile?40:20,bq,93);
        selectBarcodes(profile);
        Path bam=o.containsKey("bam")?input("bam"):null, prefix=null;
        if(bam!=null) {
            for(String tag:List.of("tag-group","tag-umi")) if(o.containsKey(tag) && !o.get(tag).matches("[A-Za-z][A-Za-z0-9]"))
                throw new IOException("Invalid two-character SAM tag in --"+tag);
        } else {
            forbid("sites","tag-group","tag-umi");
            prefix=Path.of(required(o,"pileup")).toAbsolutePath().normalize();
            for(String ext:List.of(".cel.gz",".var.gz",".plp.gz")) track(Path.of(prefix+ext));
            Path settings=Path.of(prefix+".properties");
            if(Files.isRegularFile(settings)) {
                Properties props=new Properties();try(var f=Files.newBufferedReader(track(settings))) {props.load(f);}
                int actual=Integer.parseInt(props.getProperty("min_mq"));
                manifest.put("pileup_min_mq",actual);
                if((!profile.equals("DEFAULT") || o.containsKey("min-mq")) && actual!=mq)
                    throw new IOException("Pileup mapping-quality cutoff "+actual+" differs from requested "+mq+". Rebuild from BAM.");
                int originalBq=Integer.parseInt(props.getProperty("min_bq"));
                int originalCap=Integer.parseInt(props.getProperty("cap_bq"));
                if(originalBq>bq || originalCap<cap) warnings.add("The input pileup already filtered or capped base qualities more strictly than requested. Rebuild from BAM to recover the original quality range.");
            } else {
                if(o.containsKey("min-mq") || !profile.equals("DEFAULT")) throw new IOException("Mapping quality is absent from raw pileups. Use a BAM or a packaged pileup with a recorded cutoff for this profile.");
                warnings.add("Imported pileup has no mapping-quality provenance. Check its generating filters before interpreting donor calls.");
            }
        }
        if(!ref && bam!=null) {
            prefix=work.resolve("pileup");
            int pileCap=integer(o,"cap-bq",40,bq,93);
            List<String> cmd=new ArrayList<>(List.of("dsc-pileup","--sam",bam.toString(),"--vcf",input("sites").toString(),"--out","pileup","--skip-umi"));
            readArgs(cmd,mq,bq,pileCap);addSelection(cmd);
            stage(cmd);
            long cells=PopscleTables.rows(Path.of(prefix+".cel.gz"),"#DROPLET_ID\tBARCODE\t");
            long sites=PopscleTables.rows(Path.of(prefix+".var.gz"),"#SNP_ID\tCHROM\tPOS\t");
            long observations=PopscleTables.rows(Path.of(prefix+".plp.gz"),"#DROPLET_ID\tSNP_ID\tALLELES\tBASEQS");
            manifest.put("pileup_cells",cells);manifest.put("pileup_variants",sites);manifest.put("pileup_observations",observations);
            Files.writeString(Path.of(prefix+".properties"),"min_mq="+mq+"\nmin_bq="+bq+"\ncap_bq="+pileCap+"\n");
            if(observations==0) {
                if(!pile) throw new IOException("No allele observations in the pileup. Check contig names, barcodes, tags and read quality.");
                warnings.add("No allele observations passed the filters. Check the genome build, assay tags and barcode list.");
            }
            if(pile) return;
        }
        if(ref) {
            Path geno=input("genotypes");
            List<String> names=VireoAssignments.samples(geno,true);
            Set<String> donors=new LinkedHashSet<>(names);
            String field=o.getOrDefault("field",profile.equals("P187")?"GT":"GP");
            if(!Set.of("GT","PL","GP").contains(field)) throw new IOException("Choose GT, GP or PL");
            List<String> cmd=new ArrayList<>(List.of("demuxlet","--vcf",geno.toString(),"--field",field,"--out","calls",
                "--min-mac",String.valueOf(integer(o,"min-mac",profile.equals("P187")?4:1,0,Integer.MAX_VALUE)),
                "--min-callrate",String.valueOf(fraction("min-callrate",profile.equals("P187")?0.95:0.5))));
            if(o.containsKey("sample-list")) {
                Path samples=input("sample-list");Set<String> selected=PopscleTables.names(samples);
                if(!donors.containsAll(selected)) throw new IOException("Sample list contains donors missing from the genotype VCF");
                donors=selected;cmd.addAll(List.of("--sm-list",samples.toString()));
            }
            if(donors.size()<2) throw new IOException("Supply at least two candidate genotypes for doublet testing");
            if(profile.equals("P187") && donors.size()!=40) warnings.add("P187 supplied 40 candidate donors per well. This reference supplies "+donors.size()+".");
            if(profile.equals("P192") && !o.containsKey("field")) warnings.add("P192 reports imputed genotypes without specifying a field. GP was selected. Check your VCF before interpreting assignments.");
            if(bam!=null) {cmd.addAll(List.of("--sam",bam.toString()));readArgs(cmd,mq,bq,cap);}
            else {cmd.addAll(List.of("--plp",prefix.toString(),"--min-BQ",""+bq,"--cap-BQ",""+cap));}
            addSelection(cmd);addPrior(cmd);stage(cmd);
            manifest.put("candidate_donors",donors.size());manifest.put("genotype_field",field);
            emit(work.resolve("calls.best"),donors);
        } else {
            int n=integer(o,"n-donors",0,2,Integer.MAX_VALUE);
            List<String> cmd=new ArrayList<>(List.of("freemuxlet","--plp",prefix.toString(),"--nsample",""+n,"--out","calls",
                "--seed",""+integer(o,"seed",19,1,Integer.MAX_VALUE),"--min-BQ",""+bq,"--cap-BQ",""+cap));
            addSelection(cmd);addPrior(cmd);stage(cmd);
            Set<String> clusters=new LinkedHashSet<>();for(int i=0;i<n;i++) clusters.add(Integer.toString(i));
            var samples=VireoAssignments.samples(work.resolve("calls.clust1.vcf.gz"),true);
            if(!samples.equals(clusters.stream().map(s->"CLUST"+s).toList())) throw new IOException("Cluster genotype VCF and requested cluster count differ");
            manifest.put("inferred_clusters",n);
            emit(work.resolve("calls.clust1.samples.gz"),clusters);
        }
    }
    private void selectBarcodes(String profile) throws IOException {
        boolean liver=profile.equals("P187");
        if(o.containsKey("rna-umis")) {
            forbid("barcodes");
            int min=integer(o,"min-rna-umis",liver?1000:0,0,Integer.MAX_VALUE);
            barcodes=PopscleTables.eligible(input("rna-umis"),min);
            selection=work.resolve("selected-barcodes.tsv");Files.write(selection,barcodes);
            manifest.put("minimum_expression_umis",min);
        } else {
            forbid("min-rna-umis");
            if(o.containsKey("barcodes")) {selection=input("barcodes");barcodes=PopscleTables.names(selection);}
            else if(liver) throw new IOException("P187 needs --rna-umis or --barcodes already filtered to at least 1000 RNA UMIs");
            if(liver) warnings.add("The supplied barcode list is assumed to have been filtered on at least 1,000 expression UMIs. Check the source expression matrix.");
        }
        if(barcodes!=null) manifest.put("selected_barcodes",barcodes.size());
    }
    private void addSelection(List<String> cmd) {if(selection!=null) cmd.addAll(List.of("--group-list",selection.toString()));}
    private void readArgs(List<String> cmd,int mq,int bq,int cap) {
        cmd.addAll(List.of("--min-MQ",""+mq,"--min-BQ",""+bq,"--cap-BQ",""+cap,"--tag-group",o.getOrDefault("tag-group","CB"),"--tag-UMI",o.getOrDefault("tag-umi","UB")));
    }
    private double fraction(String key,double fallback) throws IOException {
        double value=number(o,key,fallback);
        if(value<0 || value>1) throw new IOException("Expected a fraction in --"+key);
        return value;
    }
    private void addPrior(List<String> cmd) throws IOException {
        if(o.containsKey("doublet-prior")) {
            double prior=fraction("doublet-prior",0.5);
            if(prior==0 || prior==1) throw new IOException("Doublet prior must lie strictly between zero and one");
            cmd.addAll(List.of("--doublet-prior",Double.toString(prior)));
        }
    }
    private void stage(List<String> arguments) throws IOException,InterruptedException {
        String name=arguments.get(0);List<String> cmd=new ArrayList<>();cmd.add(exe.toString());cmd.addAll(arguments);
        Process child=new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true).redirectOutput(dir.resolve(name+".log").toFile()).start();
        int rc;
        try {rc=child.waitFor();} catch(InterruptedException ex) {child.destroyForcibly();Thread.currentThread().interrupt();throw ex;}
        if(rc!=0) throw new IOException(name+" exited "+rc+". Inspect "+name+".log. Pileup requires valid population AF or AC/AN. Check the VCF fields and aligned contigs.");
    }
    private void emit(Path input,Set<String> donors) throws IOException {
        PopscleTables.Calls counts;
        try {counts=PopscleTables.singlets(input,work.resolve("singlets.tsv"),barcodes,donors);}
        catch(IOException failure) {
            if(input.startsWith(work) && Files.isRegularFile(input))
                Files.move(input,dir.resolve("invalid-"+input.getFileName()));
            throw failure;
        }
        manifest.put("negative_best_posterior_field",counts.negativeConfidence());
        warnings.add("In popscle v0.1-beta BEST.POSTERIOR is not uniformly a probability. Demuxlet writes a log-scale value for SNG and AMB and exponentiates DBL. Freemuxlet writes log-scale values for all types. Do not apply a probability cutoff to this field. "+counts.negativeConfidence()+" rows have negative values.");
        manifest.put("singlets",counts.singlets());manifest.put("doublets",counts.doublets());manifest.put("ambiguous",counts.ambiguous());
        manifest.put("classified_barcodes",counts.barcodes().size());
        if(barcodes!=null && counts.barcodes().size()!=barcodes.size()) warnings.add((barcodes.size()-counts.barcodes().size())+" requested barcodes have no output row. Inspect allelic coverage and quality filters.");
        if(counts.singlets()==0) warnings.add("No singlets were called. Inspect allele coverage, pool composition and the complete droplet table.");
    }
}
