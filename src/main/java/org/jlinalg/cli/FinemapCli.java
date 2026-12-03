/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.zip.GZIPInputStream;
import static org.jlinalg.cli.FollowupSupport.*;

/** Single-locus adapters for the published BBJ, UKB and human QTL analyses. */
final class FinemapCli {
    private FinemapCli() {}
    static final Map<String,String> SHA=Map.of(
            "1.3.1","7ec11904ab5ce63b18902af5c15cf37744909a9949d14a8d1fe06b67c369f6f0",
            "1.4","2c92f4a1d0b15f7e671966b56c7a47be06d227886e767848202bf665d69ccd31");
    private static final Set<String> OPTIONS=Set.of("profile","z","ld","ld-variants","bcor","samples",
            "threads","executable","susie-pips","out","timeout-seconds");
    private static final class Unavailable extends IOException {
        private static final long serialVersionUID=1L;
        Unavailable(String message) { super(message); }
    }
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) {
            out.println("""
                    finemap --profile bbj|qtl|ukb --z LOCUS.z --samples GWAS_N --out NEW_DIRECTORY
                      Dense signed LD: --ld MATRIX --ld-variants AXIS (rsid chromosome position allele1 allele2)
                      Binary LD for bbj/ukb: --bcor FILE
                      --executable /private/path/to/finemap [--threads N] [--timeout-seconds S]
                      bbj: FINEMAP 1.4, caps 10 and 20; ukb: FINEMAP 1.4, cap 10.
                      qtl: FINEMAP 1.3.1 defaults; optional --susie-pips TSV (rsid, pip).
                      finemap consensus --finemap-pips TSV --susie-pips TSV --out NEW_DIRECTORY
                      Compute minimum PIPs for one trait and locus from two existing rsid/pip tables.
                      See docs/finemap.md for licensed installation, study inputs and missing-PIP handling.
                    """); return 0;
        }
        try {
            boolean consensus=args[0].equals("consensus");
            var opts=consensus?options(Arrays.copyOfRange(args,1,args.length),Set.of("finemap-pips","susie-pips","out")):options(args,OPTIONS);
            int[] code={0};
            externalTransaction(opts,consensus?"finemap-consensus":"finemap",(dir,manifest)->{
                Path work=Files.createDirectory(dir.resolve("work"));
                var warnings=new ArrayList<String>();
                try {
                    if (consensus) {
                        Path fm=Path.of(required(opts,"finemap-pips")),su=Path.of(required(opts,"susie-pips"));
                        Path fits=Files.createDirectory(work.resolve("fits"));
                        int missing=FinemapTables.writeConsensus(FinemapTables.pipTable(fm),FinemapTables.pipTable(su),fits.resolve("consensus.tsv"));
                        manifest.put("pip_input_sha256",Map.of("finemap",hash(fm),"susie",hash(su)));
                        warnings.add("Compare both tables from the same locus and trait. "+missing+" variants occur in just one table and have NA consensus.");
                    } else fit(opts,work,dir,manifest,warnings);
                    Files.move(work.resolve("fits"),dir.resolve("results"));
                } catch (Unavailable ex) {
                    code[0]=3;
                    warnings.add(ex.getMessage()+" Install the licensed Linux x86_64 edition with tools/literature/finemap/install.py, then supply its path using --executable. If installation is unavailable, skip this analysis.");
                } catch (Exception ex) {
                    code[0]=2;
                    warnings.add(Objects.toString(ex.getMessage(),ex.toString())+". Check the locus inputs, sample count, allele order and available run logs. Rerun in a new output directory.");
                } finally {
                    try (var paths=Files.walk(work)) {
                        for (var p:paths.sorted(Comparator.reverseOrder()).toList()) Files.delete(p);
                    }
                }
                String state=code[0]==0?"completed":code[0]==3?"skipped-dependency-unavailable":"failed";
                manifest.put("analysis_status",state);
                Files.writeString(dir.resolve("analysis-status.json"),FastpJson.json(Map.of("status",state,"exit",code[0])));
                Files.writeString(dir.resolve("WARNINGS.md"),"# FINEMAP "+state+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            Path dest=Path.of(required(opts,"out")).toAbsolutePath();
            err.println("FINEMAP "+(code[0]==0?"completed":code[0]==3?"SKIPPED":"FAILED")+". Read "+dest.resolve("WARNINGS.md"));
            if (code[0]==0) out.println(dest.resolve("results"));
            return code[0];
        } catch (Exception ex) { err.println("FINEMAP FAILED. "+ex.getMessage()); return 2; }
    }

    private static void fit(Map<String,String> o,Path work,Path dir,Map<String,Object> manifest,List<String> warnings) throws Exception {
        String profile=required(o,"profile");
        boolean qtl=profile.equals("qtl"),bbj=profile.equals("bbj");
        if (!qtl && !bbj && !profile.equals("ukb")) throw new IOException("Select bbj, qtl or ukb");
        int samples=integer(o,"samples",-1,2,Integer.MAX_VALUE);
        boolean binary=o.containsKey("bcor");
        if (binary==o.containsKey("ld") || binary==o.containsKey("ld-variants"))
            throw new IOException("Supply --bcor or both --ld and --ld-variants");
        if (qtl && (binary || o.containsKey("threads"))) throw new IOException("QTL 1.3.1 requires dense LD and uses its default search settings");
        if (!qtl && o.containsKey("susie-pips")) throw new IOException("--susie-pips requires the qtl profile");
        int threads=integer(o,"threads",1,1,Integer.MAX_VALUE);
        int timeout=integer(o,"timeout-seconds",0,0,Integer.MAX_VALUE);
        String edition=qtl?"1.3.1":"1.4";
        manifest.put("edition",edition);
        Path exe=Path.of(o.getOrDefault("executable","finemap_v"+edition+"_x86_64")).toAbsolutePath();
        if (!Files.isRegularFile(exe) || !Files.isExecutable(exe) || !hash(exe).equals(SHA.get(edition)))
            throw new Unavailable("The required FINEMAP "+edition+" executable is missing, inaccessible or has a different SHA-256.");
        manifest.put("runtime_sha256",SHA.get(edition));
        Path z=stage(o,"z",work,"input.z");
        var variants=FinemapTables.variants(z,true);
        String ldName=binary?"input.bcor":"input.ld";
        Path ld=stage(o,binary?"bcor":"ld",work,ldName);
        var hashes=new LinkedHashMap<String,String>();
        for (String name:List.of("z","ld","ld-variants","bcor","susie-pips")) {
            if (o.containsKey(name)) hashes.put(name,hash(Path.of(o.get(name))));
        }
        manifest.put("locus_input_sha256",hashes);
        manifest.put("variant_count",variants.size());
        if (binary) {
            long nLd=FinemapTables.bcorSamples(ld,variants);
            manifest.put("ld_sample_count",nLd);
            if (nLd!=samples && !bbj) throw new IOException("UKB GWAS and BCOR sample counts differ");
            if (nLd!=samples) warnings.add("The LD panel contains "+nLd+" samples and the GWAS uses "+samples+". BBJ enables --force-n-samples.");
        } else {
            var axis=FinemapTables.variants(Path.of(o.get("ld-variants")),false);
            if (!Arrays.equals(axis.values().toArray(),variants.values().toArray())) throw new IOException("LD variant IDs, order or alleles differ from Z");
            FinemapTables.denseLd(ld,variants.size(),qtl);
            if (bbj) warnings.add("This run uses supplied dense LD. The published BBJ script reads a dosage BCOR panel.");
        }
        if (bbj) warnings.add("The BBJ profile requests both causal-count caps. Follow the study's locus-selection rule before reporting a marginal probability.");
        if (qtl && !o.containsKey("susie-pips")) warnings.add("No SuSiE PIPs were supplied. Provide the matching SuSiE 0.11.43 PIPs to obtain the paper's minimum-PIP calls.");
        if (profile.equals("ukb")) warnings.add("Confirm that the LD panel contains the same participants as the trait GWAS.");
        Path fits=Files.createDirectory(work.resolve("fits"));
        var commands=new ArrayList<List<String>>();
        manifest.put("commands",commands);
        for (int cap:bbj?new int[]{10,20}:new int[]{qtl?0:10}) {
            String name=cap==0?"default":"cap-"+cap;
            Path fit=Files.createDirectory(fits.resolve(name));
            String header="z;"+(binary?"bcor":"ld")+";snp;config;cred;log;n_samples";
            Files.writeString(fit.resolve("master"),header+"\n../../input.z;../../"+ldName+";locus.snp;locus.config;locus.cred;locus.log;"+samples+"\n");
            var cmd=new ArrayList<>(List.of(exe.toString(),"--sss","--in-files","master"));
            if (!qtl) cmd.addAll(List.of("--n-causal-snps",Integer.toString(cap),"--n-threads",Integer.toString(threads)));
            if (bbj) cmd.addAll(List.of("--force-n-samples","--log"));
            commands.add(cmd);
            Path log=dir.resolve(name+".log");
            runProcess(fit,cmd,log,timeout);
            var pip=FinemapTables.marginal(fit.resolve("locus.snp"),variants);
            verifyConfigurations(fit.resolve("locus.config"),variants.keySet());
            try (var files=Files.list(fit)) {
                if (files.noneMatch(p->p.getFileName().toString().matches("locus\\.cred[0-9]*") && p.toFile().length()>0))
                    throw new IOException("Upstream omitted credible set output for "+name);
            }
            if (qtl && o.containsKey("susie-pips")) {
                int missing=FinemapTables.consensus(Path.of(o.get("susie-pips")),pip,fit.resolve("consensus.tsv"));
                if (missing>0) warnings.add(missing+" FINEMAP variants lack a supplied SuSiE PIP. Their consensus and causal call are NA.");
            }
            // Record the actual master for provenance; its staged input paths are temporary.
            Files.move(fit.resolve("master"),fit.resolve("master.used"));
        }
    }
    private static Path stage(Map<String,String> opts,String key,Path work,String name) throws IOException {
        Path input=Path.of(required(opts,key)).toRealPath(),target=work.resolve(name);
        if (input.getFileName().toString().endsWith(".gz")) {
            try (var stream=new GZIPInputStream(Files.newInputStream(input))) { Files.copy(stream,target); }
        } else {
            try { Files.createSymbolicLink(target,input); }
            catch (UnsupportedOperationException | IOException ex) { Files.copy(input,target); }
        }
        return target;
    }
    private static void runProcess(Path cwd,List<String> cmd,Path log,int timeout) throws Exception {
        Process process;
        try {
            process=new ProcessBuilder(cmd).directory(cwd.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        } catch (IOException ex) { throw new Unavailable("Could not launch FINEMAP: "+ex.getMessage()); }
        try {
            if (timeout>0 && !process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("FINEMAP exceeded the requested timeout");
            int status=process.waitFor();
            if (status!=0) throw new IOException("Upstream FINEMAP exited with code "+status+". Inspect "+log.getFileName());
        } finally {
            if (process.isAlive()) { process.destroyForcibly(); process.waitFor(); }
        }
    }
    private static void verifyConfigurations(Path path,Set<String> ids) throws IOException {
        try (var in=Files.newBufferedReader(path)) {
            var columns=Arrays.asList(FinemapTables.fields(in.readLine()));
            int config=columns.indexOf("config"),prob=columns.indexOf("prob");
            if (config<0 || prob<0) throw new IOException("Missing causal configuration columns");
            int count=0;
            for (String line;(line=in.readLine())!=null;) {
                String[] row=FinemapTables.fields(line);
                if (row.length!=columns.size()) throw new IOException("Incomplete causal configuration row");
                FinemapTables.probability(row[prob]);
                for (String id:row[config].split(",")) if (!ids.contains(id)) throw new IOException("Unknown SNP in configuration: "+id);
                count++;
            }
            if (count==0) throw new IOException("Upstream returned no causal configurations");
        }
    }
}
