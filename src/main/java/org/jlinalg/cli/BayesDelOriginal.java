/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.FollowupSupport.*;

final class BayesDelOriginal {
    private BayesDelOriginal() {}
    static final String PLUGIN_SHA = "f953f6cddacb19cbb2a88a51034d2ced83e861c141ac9a01a7538e86f81e8baa";
    static final String HELP = """
            bayesdel original --input VCF --build GRCh37|GRCh38 --model addAF|noAF --scores BGZF
                --reference FASTA (--gff INDEXED_GFF_GZ | --cache-dir VEP_CACHE) --out NEW
                [--vep /path/to/vep --plugin-dir DIRECTORY --timeout-seconds 3600]
            Runs Ensembl VEP 115.2 and its release-115 BayesDel plugin.
            """;
    private static final Path DEFAULT = Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","bayesdel","vep-115.2");
    private static final String FORMAT = "Allele|ALLELE_NUM|Feature|Consequence|BayesDel";
    static int run(String[] args,PrintStream out,PrintStream err) {
        try {
            var o=options(args,Set.of("input","out","build","model","scores","reference","gff","cache-dir","vep","plugin-dir","timeout-seconds"));
            return VariantScoreAnalysis.execute("BayesDel","original",o,out,err,(work,manifest,warnings)->analyze(o,work,manifest,warnings));
        } catch (IllegalArgumentException e) { err.println("FAIL2. "+e.getMessage()+". See bayesdel --help."); return 2; }
    }
    private static Path existing(String file) throws IOException {
        Path p=Path.of(file).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p)) throw new VariantScoreAnalysis.Unavailable("Missing file "+p);
        return p;
    }
    private static void call(List<String> args,Path work,String log,int timeout) throws Exception {
        var builder=new ProcessBuilder(args).directory(work.toFile()).redirectErrorStream(true).redirectOutput(work.resolve(log).toFile());
        var env=builder.environment();
        env.put("PATH",Path.of(args.get(0)).getParent()+File.pathSeparator+env.getOrDefault("PATH",""));
        env.put("HOME",work.toString()); env.remove("PERL5LIB");
        Process p=builder.start();
        try {
            if (!p.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("VEP exceeded --timeout-seconds "+timeout);
            if (p.exitValue()!=0) try (var lines=Files.lines(work.resolve(log))) {
                String message=lines.map(String::strip).filter(v->!v.isEmpty()&&!v.startsWith("---")).limit(4)
                        .reduce((a,b)->a+" "+b).orElse("No upstream diagnostic");
                throw new IOException("Ensembl VEP exited "+p.exitValue()+". "+message);
            }
        } finally {
            if (p.isAlive()) { OwnedProcesses.descendants(p).forEach(ProcessHandle::destroyForcibly); p.destroyForcibly(); }
        }
    }
    private static void alias(Path folder,String name,Path file) throws IOException {
        Files.createSymbolicLink(folder.resolve(name),file);
    }
    private static void analyze(Map<String,String> o,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        String model=required(o,"model"), build=required(o,"build");
        if (!Set.of("addAF","noAF").contains(model)||!Set.of("GRCh37","GRCh38").contains(build))
            throw new IOException("Select --model addAF or noAF and --build GRCh37 or GRCh38");
        if (o.containsKey("gff")==o.containsKey("cache-dir")) throw new IOException("Supply either --gff or --cache-dir");
        int timeout=integer(o,"timeout-seconds",3600,1,86400);
        Path input=existing(required(o,"input")), scores=existing(required(o,"scores")), reference=existing(required(o,"reference"));
        if (!System.getProperty("os.name").equals("Linux")) throw new VariantScoreAnalysis.Unavailable("Run the original VEP adapter on Linux");
        Path vep=existing(o.getOrDefault("vep",DEFAULT.resolve("bin/vep").toString()));
        if (!Files.isExecutable(vep)) throw new VariantScoreAnalysis.Unavailable("Make the VEP launcher executable at "+vep);
        Path plugin=existing(Path.of(o.getOrDefault("plugin-dir",DEFAULT.resolve("Plugins").toString())).resolve("BayesDel.pm").toString());
        if (!hash(plugin).equals(PLUGIN_SHA)) throw new VariantScoreAnalysis.Unavailable("Restore Ensembl's release-115 BayesDel.pm documented in ORIGINAL.md");
        Path runtime=Files.createDirectory(work.resolve("runtime"));
        call(List.of(vep.toString(),"--help"),runtime,"version.log",Math.min(60,timeout));
        if (!Files.readString(runtime.resolve("version.log")).matches("(?s).*ensembl-vep\\s*:\\s*115\\.2(?:\\s|$).*"))
            throw new VariantScoreAnalysis.Unavailable("Configure Ensembl VEP 115.2 with --vep");
        // The unmodified plugin invokes tabix through a shell. Pass it a fixed local filename.
        alias(runtime,"scores.gz",scores); alias(runtime,"scores.gz.tbi",existing(scores+".tbi"));
        try (var reader=IntogenTables.reader(scores)) {
            String header=reader.readLine();
            String[] fields=header==null?new String[0]:header.split("\\t",-1);
            if (fields.length<5||!header.startsWith("#")||!fields[4].equalsIgnoreCase("BayesDel_nsfp33a_"+model))
                throw new IOException("Score header disagrees with --model "+model+" or is outside the author table format");
        }
        boolean compressed=reference.getFileName().toString().endsWith(".gz");
        String fasta=compressed?"reference.fa.gz":"reference.fa";
        alias(runtime,fasta,reference); alias(runtime,fasta+".fai",existing(reference+".fai"));
        if(compressed) alias(runtime,fasta+".gzi",existing(reference+".gzi"));
        String vcf=input.getFileName().toString().endsWith(".gz")?"variants.vcf.gz":"variants.vcf";
        alias(runtime,vcf,input);
        var cmd=new ArrayList<>(List.of(vep.toString(),"--species","homo_sapiens","--assembly",build,
                "--format","vcf","--vcf","--input_file",vcf,"--output_file","annotated.vcf","--fasta",fasta,
                "--dir_plugins",plugin.getParent().toString(),"--plugin","BayesDel,file=scores.gz","--fields",FORMAT.replace('|',','),
                "--allele_number","--no_stats","--safe","--warning_file","warnings.txt"));
        if(o.containsKey("gff")) {
            Path gff=existing(required(o,"gff"));
            alias(runtime,"genes.gff.gz",gff); alias(runtime,"genes.gff.gz.tbi",existing(gff+".tbi"));
            // VEP enters offline mode for a local GFF. An explicit --offline additionally requires a cache.
            cmd.addAll(List.of("--gff","genes.gff.gz")); manifest.put("gff_sha256",hash(gff));
        } else {
            Path cache=Path.of(required(o,"cache-dir")).toAbsolutePath().normalize();
            if (!Files.isDirectory(cache)) throw new VariantScoreAnalysis.Unavailable("Restore VEP's human cache at "+cache);
            cmd.addAll(List.of("--offline","--cache","--dir_cache",cache.toString(),"--cache_version","115"));
        }
        call(cmd,runtime,"execution.log",timeout);
        Path annotated=Files.move(runtime.resolve("annotated.vcf"),work.resolve("annotated.vcf"));
        summarize(annotated,work,manifest,warnings);
        Path notices=runtime.resolve("warnings.txt");
        if(Files.isRegularFile(notices)&&Files.size(notices)>0) {
            Files.move(notices,work.resolve("vep-warnings.txt"));
            warnings.add("Read vep-warnings.txt for the original VEP diagnostics.");
        }
        manifest.put("plugin_sha256",PLUGIN_SHA); manifest.put("scores_sha256",hash(scores)); manifest.put("vep","115.2");
        manifest.put("assembly",build); manifest.put("score_model",model); removeTree(runtime);
    }
    static void summarize(Path annotated,Path work,Map<String,Object> manifest,List<String> warnings) throws IOException {
        long records=0,rows=0,scored=0,missing=0;
        boolean format=false;
        try(var input=Files.newBufferedReader(annotated); var tab=VariantScoreAnalysis.output(work,"annotations.tsv",
                "chrom","pos","id","ref","alt","alt_index","vep_allele","feature","consequence","score")) {
            String line;
            while((line=input.readLine())!=null) {
                if(line.startsWith("##INFO=<ID=CSQ,")) format=line.contains("Format: "+FORMAT+"\"");
                if(line.startsWith("#")) continue;
                if(!format) throw new IOException("VEP output lacks the requested BayesDel CSQ header");
                String[] field=line.split("\\t",-1);
                if(field.length<8) throw new IOException("Malformed upstream VCF data row");
                records++;
                String[] alts=field[4].split(",",-1);
                boolean[] seen=new boolean[alts.length];
                for(String item:field[7].split(";")) if(item.startsWith("CSQ=")) {
                    for(String annotation:item.substring(4).split(",")) {
                        String[] values=annotation.split("\\|",-1);
                        if(values.length!=5) throw new IOException("Malformed original VEP CSQ entry");
                        int allele=Integer.parseInt(values[1]);
                        if(allele<1||allele>alts.length) throw new IOException("Invalid upstream ALLELE_NUM");
                        if(!values[4].isEmpty()) {
                            if(!Double.isFinite(Double.parseDouble(values[4]))) throw new IOException("Nonfinite upstream BayesDel score");
                            scored++; seen[allele-1]=true;
                        }
                        tab.printRecord(field[0],field[1],field[2],field[3],alts[allele-1],allele,values[0],values[2],values[3],values[4]); rows++;
                    }
                }
                for(boolean hit:seen) if(!hit) missing++;
            }
        }
        if(!format||records==0) throw new IOException("VEP produced no usable input records or BayesDel header");
        if(missing>0) warnings.add(missing+" alternate-allele observations have no upstream BayesDel score. Check reference coverage and alleles.");
        manifest.put("vcf_records",records); manifest.put("consequences",rows);
        manifest.put("scored_consequences",scored); manifest.put("unscored_alternates",missing);
    }
}
