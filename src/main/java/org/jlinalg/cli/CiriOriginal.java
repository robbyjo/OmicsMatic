/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import org.yaml.snakeyaml.LoaderOptions;
import org.yaml.snakeyaml.Yaml;
import org.yaml.snakeyaml.constructor.SafeConstructor;

/** Typed external execution of CIRI2 and CIRIquant. */
final class CiriOriginal {
    static final String HELP = """
        ciri detect-original --sam BWA_MEM.sam --reference genome.fa [--annotation genes.gtf] --out NEW
          [--ciri2 CIRI2.pl --perl perl --stringency high|low|none --min-mapq 10 --max-span 200000 --min-ratio X]
        ciri quantify-original --left R1.fq[.gz] --right R2.fq[.gz] --reference-config reference.yml --out NEW
          [--ciriquant EXEC --prefix sample --bed candidates.bed --bam indexed.bam --rnaser treated.gtf]
          [--anchor 5 --library-type 0|1|2 --no-fsj true|false --no-gene true|false]
        Both take --threads N and --timeout-seconds N. CIRI2 2.0.6 uses original BWA-MEM SAM.
        CIRIquant 1.1.3 takes original six-column 1-based inclusive candidates. Configure matching reference
        fasta, gtf, bwa_index, hisat_index and optional tools. Relative YAML paths resolve beside the YAML file.
        """;
    private static final Path PREFIX=Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","ciri","1.1.3");
    private static final Set<String> DETECT=Set.of("sam","reference","annotation","ciri2","perl","stringency","min-mapq","max-span","min-ratio");
    private static final Set<String> QUANT=Set.of("left","right","reference-config","ciriquant","prefix","bed","bam","rnaser","anchor","library-type","no-fsj","no-gene");
    private CiriOriginal() {}

    static int run(String op,String[] args,PrintStream out,PrintStream err) {
        if(args.length==1&&args[0].equals("--help")){out.print(HELP);return 0;}
        try {
            if(!Set.of("detect-original","quantify-original").contains(op))throw new IllegalArgumentException("Unknown original operation");
            boolean detect=op.equals("detect-original");
            var keys=new HashSet<>(detect?DETECT:QUANT);keys.addAll(Set.of("out","threads","timeout-seconds"));
            var opts=FollowupSupport.options(args,keys);
            return VariantScoreAnalysis.execute(detect?"CIRI2":"CIRIquant",op,opts,out,err,(w,m,a)->execute(detect,opts,w,m,a));
        } catch(IllegalArgumentException ex){err.println("FAIL2. "+ex.getMessage()+". See ciri "+op+" --help.");return 2;}
    }
    private static Path required(Path p,String label) throws IOException {
        p=p.toAbsolutePath().normalize();
        if(!Files.isRegularFile(p))throw new VariantScoreAnalysis.Unavailable("Restore "+label);
        if(Files.size(p)==0)throw new IOException("Empty "+label);
        return p;
    }
    private static Path link(Path dir,String name,Path p) throws IOException {
        return Files.createSymbolicLink(dir.resolve(name),p.toAbsolutePath().normalize());
    }
    private static Path input(Map<String,String> o,String key,Map<String,Object> manifest,Path stage,String name) throws IOException {
        if(!o.containsKey(key))throw new IOException("Supply --"+key);
        Path p=required(Path.of(o.get(key)),"--"+key+" FILE");
        manifest.put(key+"_sha256",FollowupSupport.hash(p));return link(stage,name,p);
    }
    static List<String> settings(boolean detect,Map<String,String> o) {
        var args=new ArrayList<String>();
        if(detect) {
            args.add(switch(o.getOrDefault("stringency","high")){case "high"->"-high";case "low"->"-low";case "none"->"-0";default->throw new IllegalArgumentException("--stringency must be high, low or none");});
            args.addAll(List.of("-U",Integer.toString(FollowupSupport.integer(o,"min-mapq",10,0,30)),"-S",Integer.toString(FollowupSupport.integer(o,"max-span",200000,1,Integer.MAX_VALUE))));
            if(o.containsKey("min-ratio")){
                double v=Double.parseDouble(o.get("min-ratio"));if(!Double.isFinite(v)||v<0||v>1)throw new IllegalArgumentException("--min-ratio must be within [0,1]");
                args.addAll(List.of("-E",Double.toString(v)));
            }
        } else {
            String prefix=o.getOrDefault("prefix","sample");
            if(!prefix.matches("[A-Za-z0-9][A-Za-z0-9_.-]*"))throw new IllegalArgumentException("Use a filename-safe sample prefix");
            args.addAll(List.of("-p",prefix,"-a",Integer.toString(FollowupSupport.integer(o,"anchor",5,1,Integer.MAX_VALUE)),"-l",Integer.toString(FollowupSupport.integer(o,"library-type",0,0,2))));
            for(String flag:List.of("no-gene","no-fsj")){
                String v=o.getOrDefault(flag,"false");if(!Set.of("true","false").contains(v))throw new IllegalArgumentException("--"+flag+" must be true or false");
                if(v.equals("true"))args.add("--"+flag);
            }
        }
        return args;
    }
    private static int launch(List<String> cmd,Path dir,Path log,int timeout) throws Exception {
        Process p;
        try{p=new ProcessBuilder(cmd).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();}
        catch(IOException ex){throw new VariantScoreAnalysis.Unavailable("Restore the requested original executable and its interpreter");}
        try{
            if(!p.waitFor(timeout,TimeUnit.SECONDS))throw new IOException("Original caller exceeded its timeout. Inspect "+log.getFileName());
            return p.exitValue();
        } finally{
            if(p.isAlive()){var children=OwnedProcesses.descendants(p).toList();children.forEach(ProcessHandle::destroyForcibly);p.destroyForcibly().waitFor();for(var c:children)if(c.isAlive())c.onExit().get(10,TimeUnit.SECONDS);}
        }
    }
    private static String command(Map<String,String> o,String key,Path fallback,String name) {
        if(!o.containsKey(key))return Files.isExecutable(fallback)?fallback.toString():name;
        String v=o.get(key);return v.contains("/")||v.contains("\\")?Path.of(v).toAbsolutePath().normalize().toString():v;
    }
    private static Map<?,?> section(Map<?,?> o,String key) throws IOException {
        if(!(o.get(key) instanceof Map<?,?> m))throw new IOException("Config needs a "+key+" mapping");return m;
    }
    private static Path resolve(Map<?,?> m,String key,Path base) throws IOException {
        if(!(m.get(key) instanceof String s)||s.isBlank())throw new IOException("Missing configuration key "+key);
        return base.resolve(s).toAbsolutePath().normalize();
    }
    static Path config(Path file,Path stage) throws IOException {
        var policy=new LoaderOptions();policy.setAllowDuplicateKeys(false);Object parsed;
        try(var reader=Files.newBufferedReader(file)){parsed=new Yaml(new SafeConstructor(policy)).load(reader);}
        if(!(parsed instanceof Map<?,?> cfg))throw new IOException("Expected a CIRIquant YAML mapping");
        var refs=section(cfg,"reference");Path base=file.toAbsolutePath().getParent();
        var out=new LinkedHashMap<String,Object>();out.put("name",Objects.toString(cfg.get("name"),"reference"));
        var declared=cfg.containsKey("tools")?section(cfg,"tools"):Map.of();var tools=new LinkedHashMap<String,String>();
        for(String k:List.of("bwa","hisat2","samtools","stringtie","java","perl"))if(declared.containsKey(k)){
            Path p=required(resolve(declared,k,base),"configured "+k);
            if(!Files.isExecutable(p))throw new VariantScoreAnalysis.Unavailable("Restore executable "+k);
            tools.put(k,link(stage,"tool-"+k,p).toString());
            if(k.equals("hisat2"))linkBuilder(stage,p);
        }
        if(!tools.isEmpty())out.put("tools",tools);
        var references=new LinkedHashMap<String,String>();Path fasta=required(resolve(refs,"fasta",base),"reference FASTA");
        references.put("fasta",link(stage,"reference.fa",fasta).toString());
        if(Files.isRegularFile(Path.of(fasta+".fai")))link(stage,"reference.fa.fai",Path.of(fasta+".fai"));
        references.put("gtf",link(stage,"reference.gtf",required(resolve(refs,"gtf",base),"reference GTF")).toString());
        Path bwa=resolve(refs,"bwa_index",base),hisat=resolve(refs,"hisat_index",base);
        for(String ext:List.of(".amb",".ann",".bwt",".pac",".sa"))link(stage,"bwa-index"+ext,required(Path.of(bwa+ext),"BWA index "+ext));
        String ext=Files.isRegularFile(Path.of(hisat+".1.ht2"))?".ht2":".ht2l";
        for(int n=1;n<=8;n++)link(stage,"hisat-index."+n+ext,required(Path.of(hisat+"."+n+ext),"HISAT2 index part "+n));
        references.put("bwa_index",stage.resolve("bwa-index").toString());references.put("hisat_index",stage.resolve("hisat-index").toString());
        out.put("reference",references);return Files.writeString(stage.resolve("config.yml"),new Yaml().dump(out));
    }
    static void linkBuilder(Path stage,Path aligner) throws IOException {
        Path builder=required(Path.of(aligner+"-build"),"hisat2-build alongside the configured HISAT2 aligner");
        if(!Files.isExecutable(builder))throw new VariantScoreAnalysis.Unavailable("Restore executable hisat2-build");
        link(stage,"tool-hisat2-build",builder);
    }
    private static void execute(boolean detect,Map<String,String> o,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        int threads=FollowupSupport.integer(o,"threads",2,1,Integer.MAX_VALUE),timeout=FollowupSupport.integer(o,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        requireSupportedHost(System.getProperty("os.name"));
        var args=settings(detect,o);var stage=Files.createTempDirectory("omicsmatic-ciri-").toAbsolutePath();
        Path root=work.getParent(),log=root.resolve("caller.log"),version=root.resolve("version.log");
        String release=detect?"2.0.6":"1.1.3";
        try{
            if(!stage.toString().matches("[A-Za-z0-9_./-]+"))throw new IOException("Set java.io.tmpdir to a Linux path containing only shell-safe filename characters");
            var cmd=new ArrayList<String>();Path result=Files.createDirectory(work.resolve("original")),alias=link(stage,"results",result);
            String prefix=o.getOrDefault("prefix","sample");
            if(detect){
                Path script=required(Path.of(o.getOrDefault("ciri2",PREFIX.resolve("lib/python2.7/site-packages/libs/CIRI2.pl").toString())),"--ciri2 CIRI2.pl (2.0.6)");
                String perl=command(o,"perl",Path.of("/usr/bin/perl"),"perl");cmd.addAll(List.of(perl,script.toString()));
                if(launch(List.of(perl,script.toString(),"-H"),stage,version,Math.min(timeout,60))!=0||Files.readAllLines(version).stream().noneMatch(l->l.trim().matches("Version:\\s+2\\.0\\.6")))
                    throw new VariantScoreAnalysis.Unavailable("Restore CIRI2 2.0.6 and Perl. Inspect version.log");
                Path sam=input(o,"sam",manifest,stage,"observed.sam");
                cmd.addAll(List.of("-I",sam.toString(),"-F",input(o,"reference",manifest,stage,"reference.fa").toString(),"-O",alias.resolve("calls.ciri").toString(),"-G",alias.resolve("detection.log").toString(),"-T",Integer.toString(threads)));
                if(o.containsKey("annotation"))cmd.addAll(List.of("-A",input(o,"annotation",manifest,stage,"annotation.gtf").toString()));
            } else {
                String exe=command(o,"ciriquant",PREFIX.resolve("bin/omicsmatic-ciriquant"),"CIRIquant");cmd.add(exe);
                if(launch(List.of(exe,"--version"),stage,version,Math.min(timeout,60))!=0||Files.readAllLines(version).stream().noneMatch(x->x.strip().equals("CIRIquant 1.1.3")))
                    throw new VariantScoreAnalysis.Unavailable("Restore CIRIquant 1.1.3 with its original Python 2 environment. Inspect version.log");
                if(!o.containsKey("reference-config"))throw new IOException("Supply --reference-config reference.yml");
                Path cfg=required(Path.of(o.get("reference-config")),"--reference-config reference.yml");
                manifest.put("config_sha256",FollowupSupport.hash(cfg));cmd.addAll(List.of("--config",config(cfg,stage).toString()));
                for(String k:List.of("left","right")){
                    boolean gz=o.getOrDefault(k,"").toLowerCase(Locale.ROOT).endsWith(".gz");
                    cmd.addAll(List.of(k.equals("left")?"-1":"-2",input(o,k,manifest,stage,k+(gz?".fq.gz":".fq")).toString()));
                }
                for(String k:List.of("bed","bam","rnaser"))if(o.containsKey(k)){
                    Path p=input(o,k,manifest,stage,"input."+k);
                    if(k.equals("bed"))validateBed(p);
                    if(k.equals("bam")){
                        Path original=p.toRealPath();Path index=Path.of(original+".bai");
                        if(!Files.isRegularFile(index)&&original.toString().endsWith(".bam"))index=original.resolveSibling(original.getFileName().toString().replaceFirst("\\.bam$",".bai"));
                        link(stage,"input.bam.bai",required(index,"index for supplied HISAT2 BAM"));
                    }
                    cmd.addAll(List.of(k.equals("rnaser")?"--RNaseR":"--"+k,p.toString()));
                }
                cmd.addAll(List.of("-o",alias.toString(),"-t",Integer.toString(threads)));
            }
            cmd.addAll(args);manifest.put("release",release);manifest.put("settings",args);manifest.put("threads",threads);
            int exit=launch(cmd,stage,log,timeout);
            if(detect&&Files.isRegularFile(stage.resolve("CIRIerror.log"))&&Files.size(stage.resolve("CIRIerror.log"))>0)
                Files.copy(stage.resolve("CIRIerror.log"),root.resolve("CIRIerror.log"));
            checkLog(log,exit,detect,warnings);
            long rows=detect?detectionRows(result.resolve("calls.ciri")):quantRows(result.resolve(prefix+".gtf"));
            if(!detect&&!"true".equals(o.get("no-gene"))&&!Files.isRegularFile(result.resolve("gene/"+prefix+"_genes.list")))
                throw new IOException("StringTie did not supply the requested gene abundance table. Inspect caller.log and the configured tools");
            if(rows==0)warnings.add("WARNING. The original caller reported zero qualifying circular RNAs. Check depth, reference and candidate coordinates.");
            try(var summary=VariantScoreAnalysis.output(work,"summary.tsv","release","operation","circRNAs")){summary.printRecord(release,detect?"detection":"quantification",rows);}
        } finally{FollowupSupport.removeTree(stage);}
    }
    static void requireSupportedHost(String os) throws IOException {
        if(os.toLowerCase(Locale.ROOT).startsWith("windows"))
            throw new VariantScoreAnalysis.Unavailable("Run the original CIRI tools on an existing Linux host with Perl or the released CIRIquant environment");
    }
    static void validateBed(Path path) throws IOException {
        Set<String> ids=new HashSet<>();
        try(var in=Files.newBufferedReader(path)){
            for(String s;(s=in.readLine())!=null;){
                String[] f=s.split("\t",-1);
                if(f.length<6||f[0].isBlank()||f[3].isBlank()||!Set.of("+","-").contains(f[5])||!ids.add(f[3]))throw new IOException("Expected unique six-column circRNA candidates with chromosome, ID and strand");
                long a=Long.parseLong(f[1]),b=Long.parseLong(f[2]);if(a<1||b<a)throw new IOException("CIRIquant candidate coordinates must be 1-based and inclusive");
            }
        }
    }
    static void checkLog(Path log,int exit,boolean detect,List<String> warnings) throws IOException {
        boolean complete=false,missing=false;long count=0;
        try(var reader=Files.newBufferedReader(log)){
            for(String l;(l=reader.readLine())!=null;){
                complete|=l.contains(detect?"CIRI finished its work":"Finished!");
                if(l.toLowerCase(Locale.ROOT).contains("warning"))count++;
                missing|=l.contains("ImportError:")||l.contains("ModuleNotFoundError:")||l.contains("Can't locate ")||l.contains("error while loading shared libraries")||l.contains("need to be specified")&&l.contains("Tool:");
            }
        }
        if(count>0)warnings.add("WARNING. The original caller issued "+count+" warning lines. Inspect caller.log.");
        if(missing&&exit!=0)throw new VariantScoreAnalysis.Unavailable("Restore the missing dependency identified in caller.log");
        if(exit!=0||!complete)throw new IOException("Original caller did not complete (exit "+exit+"). Inspect caller.log");
    }
    static long detectionRows(Path file) throws IOException {
        if(!Files.isRegularFile(file))throw new IOException("Missing original CIRI2 calls. Inspect caller.log");
        try(var reader=Files.newBufferedReader(file)){
            String header=reader.readLine();
            if(header==null||!header.startsWith("circRNA_ID\tchr\tcircRNA_start\tcircRNA_end\t#junction_reads\t")||!header.endsWith("\tjunction_reads_ID"))throw new IOException("Invalid CIRI2 output header");
            int width=header.split("\t",-1).length;long n=0;
            for(String line;(line=reader.readLine())!=null;){String[] f=line.split("\t",-1);if(f.length!=width||Long.parseLong(f[2])<=0||Long.parseLong(f[3])<Long.parseLong(f[2])||Long.parseLong(f[4])<0)throw new IOException("Invalid CIRI2 result row");n++;}
            return n;
        }
    }
    static long quantRows(Path file) throws IOException {
        if(!Files.isRegularFile(file))throw new IOException("Missing CIRIquant GTF. Inspect caller.log");
        boolean version=false,total=false,mapped=false,circular=false;long n=0;
        try(var reader=Files.newBufferedReader(file)){
            for(String line;(line=reader.readLine())!=null;){
                if(line.startsWith("##")){
                    String[] f=line.split(": ",2);
                    if(f.length==2){switch(f[0]){
                        case "##version"->version=f[1].equals("1.1.3");
                        case "##Total_Reads"->total=Long.parseLong(f[1])>=0;
                        case "##Mapped_Reads"->mapped=Long.parseLong(f[1])>=0;
                        case "##Circular_Reads"->circular=Long.parseLong(f[1])>=0;
                    }}continue;
                }
                var f=line.split("\t",-1);
                if(f.length!=9||!f[1].equals("CIRIquant")||!f[2].equals("circRNA")||Long.parseLong(f[3])<1||Long.parseLong(f[4])<Long.parseLong(f[3])||!f[8].contains("circ_id ")||!f[8].contains("bsj ")||!f[8].contains("fsj "))throw new IOException("Invalid original CIRIquant result row");
                n++;
            }
        }
        if(!(version&&total&&mapped&&circular))throw new IOException("Incomplete original 1.1.3 GTF metadata");
        return n;
    }
}
