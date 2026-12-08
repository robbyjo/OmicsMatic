/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;

/** Runs the upstream DELLY2 0.7.6 short-read operations used for human SV analysis. */
final class DellyOriginal {
    static final String HELP = """
        delly original-call --reference REF.fa --bams samples.tsv --out NEW
        delly original-genotype --reference REF.fa --bams samples.tsv --sites BCF_OR_VCF --out NEW
        delly original-filter --input BCF_OR_VCF --filter somatic --samples roles.tsv --out NEW
        delly original-filter --input BCF_OR_VCF --filter germline --out NEW
        delly original-merge --inputs files.tsv --out NEW
          --type DEL|DUP|INV|TRA|INS (default DEL). Run each type separately.
          BAM manifest header: sample_id, bam (tab-delimited). Paths are relative to the manifest.
          Somatic roles: original sample ID then tumor or control, separated by a tab.
          Merge list: one input path per line, optionally headed path.
          Call/genotype: --min-mapq N --geno-mapq N --mad-cutoff N --no-indels true|false --exclude FILE
          Filter: --min-size N --max-size N --pass-only true|false --min-alt-fraction N --min-genotyped-fraction N
          Somatic filter: --min-coverage N --max-control-fraction N. Germline: --min-gq N --deletion-ratio N --duplication-ratio N.
          Merge: --min-size N --max-size N --bp-offset N --reciprocal-overlap N --precise-only true|false --pass-only true|false
          Runtime: --executable DELLY_0.7.6 --bcftools FILE --timeout-seconds N
          original.bcf, original.bcf.csi and original.vcf preserve source site/genotype data when emitted.
          A completed discovery with no variants has summary.tsv and source.log. DELLY 0.7.6 emits no BCF in this case.
        """;
    private static final Set<String> COMMON=Set.of("out","type","executable","bcftools","timeout-seconds");
    private DellyOriginal() {}
    static int run(String op,String[] args,PrintStream out,PrintStream err) {
        if(args.length==1&&args[0].equals("--help")) {out.print(HELP);return 0;}
        try {
            Set<String> keys=new HashSet<>(COMMON);
            switch(op) {
                case "original-call","original-genotype" -> {
                    keys.addAll(List.of("reference","bams","min-mapq","geno-mapq","mad-cutoff","no-indels","exclude"));
                    if(op.equals("original-genotype")) keys.add("sites");
                }
                case "original-merge" -> keys.addAll(List.of("inputs","min-size","max-size","bp-offset","reciprocal-overlap","precise-only","pass-only"));
                case "original-filter" -> keys.addAll(List.of("input","filter","samples","min-size","max-size","min-alt-fraction","min-genotyped-fraction","min-coverage","max-control-fraction","min-gq","deletion-ratio","duplication-ratio","pass-only"));
                default -> throw new IllegalArgumentException("Unknown DELLY operation "+op);
            }
            Map<String,String> options=FollowupSupport.options(args,keys);
            return VariantScoreAnalysis.execute("DELLY",op,options,out,err,(work,m,w)->analyze(op,options,work,m,w));
        } catch(IllegalArgumentException ex) {err.println("FAIL2. "+ex.getMessage()+". See delly --help.");return 2;}
    }

    private static Path file(Path p) throws IOException {
        p=p.toAbsolutePath().normalize();
        if(!Files.isReadable(p)||!Files.isRegularFile(p)) throw new NoSuchFileException(p.toString());
        return p;
    }
    private static Path file(Map<String,String> o,String key) throws IOException {
        return file(Path.of(FollowupSupport.required(o,key)));
    }
    private static Path program(Map<String,String> options,String key,String name) throws IOException {
        Path installed=Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","delly","0.7.6","bin","delly");
        if(!options.containsKey(key)&&name.equals("delly")&&Files.isExecutable(installed)) return installed;
        String value=options.getOrDefault(key,name);Path given=Path.of(value);
        if(given.isAbsolute()||given.getNameCount()>1) {
            if(Files.isRegularFile(given)&&Files.isExecutable(given)) return given.toAbsolutePath().normalize();
        } else {
            for(String dir:System.getenv().getOrDefault("PATH","").split(Pattern.quote(File.pathSeparator))) {
                if(dir.isBlank()) continue;
                Path p=Path.of(dir).resolve(value);if(Files.isRegularFile(p)&&Files.isExecutable(p)) return p.toAbsolutePath();
            }
        }
        throw new VariantScoreAnalysis.Unavailable("Install "+(name.equals("delly")?"the original DELLY 0.7.6 binary":"BCFtools")+" and set --"+key+" to the executable path");
    }
    static LinkedHashMap<String,Path> bams(Path list) throws IOException {
        var samples=new LinkedHashMap<String,Path>();var paths=new HashSet<Path>();
        try(var in=FollowupSupport.textReader(list)) {
            if(!"sample_id\tbam".equals(in.readLine())) throw new IOException("The BAM manifest header must be sample_id and bam");
            for(String line;(line=in.readLine())!=null;) {
                if(line.isBlank()) continue;
                String[] f=line.split("\t",-1);
                if(f.length!=2||f[0].isBlank()||f[1].isBlank()) throw new IOException("Expected sample ID and BAM path in manifest");
                Path bam=file(list.toAbsolutePath().getParent().resolve(f[1]));
                if(samples.putIfAbsent(f[0],bam)!=null||!paths.add(bam.toRealPath())) throw new IOException("Repeated sample ID or BAM path in manifest: "+f[0]);
            }
        }
        if(samples.isEmpty()) throw new IOException("No sample BAM paths in manifest");
        return samples;
    }
    static Map<String,String> roles(Path path) throws IOException {
        var result=new LinkedHashMap<String,String>();
        try(var in=FollowupSupport.textReader(path)) {
            for(String line;(line=in.readLine())!=null;) {
                if(line.isBlank()||line.startsWith("#")||line.equals("sample_id\trole")) continue;
                String[] f=line.split("\t",-1);
                if(f.length!=2||f[0].isBlank()||!(f[1].equals("tumor")||f[1].equals("control"))) throw new IOException("Use a tab-separated sample ID and literal tumor or control per line");
                if(result.putIfAbsent(f[0],f[1])!=null) throw new IOException("Duplicate tumor/control label for "+f[0]);
            }
        }
        if(!result.containsValue("tumor")||!result.containsValue("control")) throw new IOException("Provide both tumor and control sample IDs for somatic filtering");
        return result;
    }
    static List<Path> listFiles(Path list) throws IOException {
        var items=new ArrayList<Path>();var seen=new HashSet<Path>();
        try(var in=FollowupSupport.textReader(list)) {
            for(String s;(s=in.readLine())!=null;) {
                if(s.isBlank()||s.startsWith("#")||s.equals("path")&&items.isEmpty()) continue;
                Path val=file(list.toAbsolutePath().getParent().resolve(s));
                if(!seen.add(val.toRealPath())) throw new IOException("Duplicate BCF/VCF in merge manifest");
                items.add(val);
            }
        }
        if(items.isEmpty()) throw new IOException("No paths in merge manifest");
        return items;
    }


    static void checkBams(Map<String,Path> samples,Path reference) throws IOException {
        Path fai=Path.of(reference+".fai");
        if(!Files.isRegularFile(fai)) throw new VariantScoreAnalysis.Unavailable("Index the FASTA with samtools faidx "+reference);
        var ref=new HashMap<String,Long>();
        for(String l:Files.readAllLines(fai)) {
            String[] f=l.split("\t",-1);
            if(f.length<5||ref.putIfAbsent(f[0],Long.parseLong(f[1]))!=null) throw new IOException("Malformed reference .fai");
        }
        List<SAMSequenceRecord> dictionary=null;
        for(var sample:samples.entrySet()) {
            Path bam=sample.getValue();
            try(var reader=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(bam.toFile())) {
                if(reader.type()!=SamReader.Type.BAM_TYPE) throw new IOException("Supply coordinate-sorted BAM for "+sample.getKey());
                if(!reader.hasIndex()) throw new VariantScoreAnalysis.Unavailable("Index "+bam+" using samtools index and restore the adjacent .bai");
                var header=reader.getFileHeader();
                if(header.getSortOrder()!=SAMFileHeader.SortOrder.coordinate) throw new IOException("Coordinate-sort and index BAM "+bam);
                var seq=header.getSequenceDictionary().getSequences();
                if(seq.isEmpty()) throw new IOException("Missing BAM sequence dictionary in "+bam);
                var names=new HashSet<String>();
                for(var rg:header.getReadGroups()) if(rg.getSample()!=null&&!rg.getSample().isBlank()) names.add(rg.getSample());
                if(names.isEmpty()) {
                    String base=bam.getFileName().toString();
                    names.add(base.replaceFirst("(?i)\\.bam$",""));
                }
                if(!names.equals(Set.of(sample.getKey()))) throw new IOException("BAM SM "+names+" does not match manifest sample "+sample.getKey());
                if(dictionary!=null&&seq.size()!=dictionary.size()) throw new IOException("All BAMs must share the same ordered reference dictionary");
                for(int i=0;i<seq.size();i++) {
                    var chrom=seq.get(i);
                    if(!Objects.equals(ref.get(chrom.getSequenceName()),(long)chrom.getSequenceLength())) throw new IOException("Reference length/name mismatch for BAM contig "+chrom.getSequenceName());
                    if(dictionary!=null&&(!dictionary.get(i).getSequenceName().equals(chrom.getSequenceName())||dictionary.get(i).getSequenceLength()!=chrom.getSequenceLength()))
                        throw new IOException("All BAMs must share the same ordered reference dictionary");
                }
                dictionary=seq;
            }
        }
    }
    private static boolean flag(Map<String,String> options,String key) {
        String v=options.getOrDefault(key,"false");
        if(!v.equals("true")&&!v.equals("false")) throw new IllegalArgumentException("--"+key+" requires true or false");
        return v.equals("true");
    }
    private static void numeric(List<String> command,Map<String,String> o,String key,String arg,boolean integral,double low,double high) {
        if(!o.containsKey(key)) return;
        String value=o.get(key);
        double n=integral?Long.parseLong(value):Double.parseDouble(value);
        if(!Double.isFinite(n)||n<low||n>high) throw new IllegalArgumentException("--"+key+" is outside its supported range");
        command.add(arg);command.add(value);
    }


    private static void process(List<String> cmd,Path stdout,Path stderr,long seconds) throws Exception {
        var pb=new ProcessBuilder(cmd);pb.redirectOutput(stdout.toFile());
        if(stdout.equals(stderr)) pb.redirectErrorStream(true); else pb.redirectError(stderr.toFile());
        Process child=pb.start();
        try {
            if(!child.waitFor(seconds,TimeUnit.SECONDS)) throw new IOException("Process timed out after "+seconds+" seconds: "+cmd.get(0));
            if(child.exitValue()!=0) {
                String message;
                try(var reader=Files.lines(stderr)) {
                    message=reader.filter(l->!l.isBlank()).reduce((a,b)->b).orElse("no diagnostic printed");
                }
                throw new IOException(Path.of(cmd.get(0)).getFileName()+" exited "+child.exitValue()+": "+message);
            }
        } finally {
            if(child.isAlive()) {
                child.descendants().forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly();
            }
        }
    }
    private static Path indexed(Path source,Path bcftools,Path stage,int ix,long timeout) throws Exception {
        String name=source.getFileName().toString();
        if((name.endsWith(".bcf")||name.endsWith(".vcf.gz"))&&(Files.isRegularFile(Path.of(source+".csi"))||name.endsWith(".vcf.gz")&&Files.isRegularFile(Path.of(source+".tbi")))) return source;
        Path target=stage.resolve("input-"+ix+".bcf");
        Path log=stage.resolve("convert.log");
        process(List.of(bcftools.toString(),"view","-Ob","--no-version","-o",target.toString(),source.toString()),log,log,timeout);
        process(List.of(bcftools.toString(),"index","--csi",target.toString()),log,log,timeout);
        return target;
    }
    private static List<String> sampleIds(Path bcftools,Path bcf,Path stage,long timeout) throws Exception {
        Path out=stage.resolve("samples.txt");
        process(List.of(bcftools.toString(),"query","-l",bcf.toString()),out,stage.resolve("query.log"),timeout);
        return Files.readAllLines(out);
    }

    /** BCFtools returns a dot for a missing INFO value, including an unpopulated flag. */
    static void checkUnfilteredSomaticRecords(BufferedReader records) throws IOException {
        for (String line; (line = records.readLine()) != null;) {
            String[] fields = line.split("\t", -1);
            if (fields.length != 4) throw new IOException("Could not inspect somatic filter annotations");
            var populated = new ArrayList<String>();
            if (!fields[2].equals(".")) populated.add("SOMATIC");
            if (!fields[3].equals(".")) populated.add("RDRATIO");
            if (!populated.isEmpty()) {
                throw new IOException("Record " + fields[0] + ":" + fields[1] + " already carries INFO/"
                    + String.join(" and INFO/", populated) + " written by a somatic filter. "
                    + "DELLY 0.7.6 requires the original unfiltered discovery or genotyping BCF as --input");
            }
        }
    }

    private static void requireUnfilteredSomaticInput(Path input, Path bcftools, Path stage, long timeout) throws Exception {
        Path annotation = stage.resolve("somatic-info.tsv");
        process(List.of(bcftools.toString(), "query", "--allow-undef-tags", "-f",
            "%CHROM\t%POS\t%INFO/SOMATIC\t%INFO/RDRATIO\n", input.toString()),
            annotation, stage.resolve("somatic-info.log"), timeout);
        try (var rows = Files.newBufferedReader(annotation)) { checkUnfilteredSomaticRecords(rows); }
    }
    static boolean noDiscovery(Path log) throws IOException {
        boolean empty=false, done=false;
        try(var in=Files.newBufferedReader(log)) {
            for(String s;(s=in.readLine())!=null;) {
                if(s.trim().equals("No structural variants found!")) empty=true;
                if(s.trim().equals("Done.")||s.trim().endsWith("] Done.")) done=true;
            }
        }
        return empty&&done;
    }


    private static void checkSites(Path input,Path bcftools,Path stage,long timeout,Path bam,String type) throws Exception {
        Path records=stage.resolve("site-check.tsv");
        process(List.of(bcftools.toString(),"query","--allow-undef-tags","-f","%CHROM\t%POS\t%INFO/SVTYPE\t%INFO/CHR2\t%INFO/END\t%INFO/CT\t%INFO/CIPOS\n",input.toString()),records,stage.resolve("site-check.log"),timeout);
        try(var reader=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(bam.toFile());
            var sites=Files.newBufferedReader(records)) {
            var dictionary=reader.getFileHeader().getSequenceDictionary();
            for(String line;(line=sites.readLine())!=null;) {
                String[] f=line.split("\t",-1);
                if(f.length!=7||f[2].equals(".")) throw new IOException("Genotyping sites must have INFO/SVTYPE on every record");
                if(!type.equals(f[2])) continue;
                var first=dictionary.getSequence(f[0]);
                var second=dictionary.getSequence(f[3].equals(".")?f[0]:f[3]);
                if(first==null||second==null)throw new IOException("A genotyping site contig is absent from the BAM/reference dictionary: "+f[0]+"/"+f[3]);
                int start=Integer.parseInt(f[1]);
                if(start<1||start>first.getSequenceLength()||f[4].equals(".")||Integer.parseInt(f[4])<1||Integer.parseInt(f[4])>second.getSequenceLength()) throw new IOException("Check genotyping site POS and INFO/END against the reference at "+f[0]+":"+start);
                if(!Set.of("3to5","5to3","3to3","5to5","NtoN").contains(f[5])) throw new IOException("Supply DELLY-compatible breakpoint orientation INFO/CT at "+f[0]+":"+start);
                if(!f[6].equals(".")&&f[6].split(",",-1).length!=2) throw new IOException("DELLY genotyping expects two CIPOS values at "+f[0]+":"+start);
            }
        }
    }


    private static void analyze(String op,Map<String,String> o,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        Path stage=Files.createDirectory(work.resolve("temporary"));
        Path delly=program(o,"executable","delly"),bcftools=program(o,"bcftools","bcftools");
        long timeout=FollowupSupport.integer(o,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        Path versions=stage.resolve("version.txt");
        process(List.of(delly.toString(),"--version"),versions,versions,timeout);
        if(!Files.readString(versions).lines().map(String::trim).anyMatch(l->l.equals("Delly version: v0.7.6")))
            throw new VariantScoreAnalysis.Unavailable("Select the original DELLY v0.7.6 from the upstream release with --executable");
        manifest.put("delly_version","0.7.6");
        process(List.of(bcftools.toString(),"--version"),versions,versions,timeout);
        manifest.put("bcftools_version",Files.readAllLines(versions).get(0));
        String type=o.getOrDefault("type","DEL").toUpperCase(Locale.ROOT);
        if(!Set.of("DEL","DUP","INV","TRA","INS").contains(type)) throw new IOException("Use a DELLY 0.7.6 type: DEL, DUP, INV, TRA or INS");
        boolean call=op.equals("original-call")||op.equals("original-genotype");
        String command=call?"call":op.substring("original-".length());
        Path bcf=work.resolve("original.bcf"),log=work.resolve("source.log");
        var cmd=new ArrayList<>(List.of(delly.toString(),command,"-t",type,"-o",bcf.toString()));
        List<String> expected=null;
        if(call) {
            Path reference=file(o,"reference");
            var samples=bams(file(o,"bams"));
            checkBams(samples,reference);
            expected=List.copyOf(samples.keySet());
            manifest.put("reference",reference.toString());manifest.put("bam_samples",expected);
            cmd.addAll(List.of("-g",reference.toString()));
            numeric(cmd,o,"min-mapq","-q",true,0,255);numeric(cmd,o,"geno-mapq","-u",true,0,255);
            numeric(cmd,o,"mad-cutoff","-s",true,0,Integer.MAX_VALUE);
            if(flag(o,"no-indels"))cmd.add("-n");
            if(o.containsKey("exclude")) cmd.addAll(List.of("-x",file(o,"exclude").toString()));
            if(op.equals("original-genotype")) {
                Path input=indexed(file(o,"sites"),bcftools,stage,0,timeout);
                checkSites(input,bcftools,stage,timeout,samples.values().iterator().next(),type);
                cmd.addAll(List.of("-v",input.toString()));
            }
            samples.values().forEach(bam->cmd.add(bam.toString()));
        } else {
            numeric(cmd,o,"min-size","-m",true,0,Integer.MAX_VALUE);numeric(cmd,o,"max-size","-n",true,0,Integer.MAX_VALUE);
            if(o.containsKey("min-size")&&o.containsKey("max-size")&&Long.parseLong(o.get("min-size"))>Long.parseLong(o.get("max-size"))) throw new IOException("Minimum size exceeds maximum size");
            if(flag(o,"pass-only")) cmd.add("-p");
            if(command.equals("merge")) {
                if(flag(o,"precise-only"))cmd.add("-c");
                numeric(cmd,o,"bp-offset","-b",true,0,Integer.MAX_VALUE);numeric(cmd,o,"reciprocal-overlap","-r",false,0,1);
                List<Path> inputs=listFiles(file(o,"inputs"));
                for(int i=0;i<inputs.size();i++) cmd.add(indexed(inputs.get(i),bcftools,stage,i,timeout).toString());
            } else {
                Path input=indexed(file(o,"input"),bcftools,stage,0,timeout);
                expected=sampleIds(bcftools,input,stage,timeout);
                String mode=o.getOrDefault("filter","somatic");
                if(!Set.of("germline","somatic").contains(mode)) throw new IOException("Use somatic or germline for --filter");
                cmd.addAll(List.of("-f",mode));
                numeric(cmd,o,"min-alt-fraction","-a",false,0,1);
                numeric(cmd,o,"min-genotyped-fraction","-r",false,0,1);
                if(mode.equals("somatic")) {
                    requireUnfilteredSomaticInput(input,bcftools,stage,timeout);
                    for(String key:List.of("min-gq","deletion-ratio","duplication-ratio")) if(o.containsKey(key)) throw new IOException("--"+key+" is for germline filtering");
                    var roles=roles(file(o,"samples"));
                    if(!expected.containsAll(roles.keySet())) throw new IOException("A tumor/control ID does not occur among the BCF samples: "+expected);
                    if(roles.size()<expected.size()) warnings.add("WARNING. BCF samples without a tumor/control role are ignored in the original somatic comparison. Check the roles and rerun if they belong to the comparison.");
                    Path labels=stage.resolve("roles.tsv");
                    try(var out=Files.newBufferedWriter(labels)) {
                        for(var r:roles.entrySet()) out.write(r.getKey()+"\t"+r.getValue()+"\n");
                    }
                    cmd.addAll(List.of("-s",labels.toString()));
                    numeric(cmd,o,"min-coverage","-v",true,0,Integer.MAX_VALUE);
                    numeric(cmd,o,"max-control-fraction","-c",false,0,1);
                } else {
                    for(String key:List.of("samples","min-coverage","max-control-fraction")) if(o.containsKey(key)) throw new IOException("--"+key+" is for somatic filtering");
                    numeric(cmd,o,"min-gq","-q",true,0,Integer.MAX_VALUE);
                    numeric(cmd,o,"deletion-ratio","-e",false,0,Double.MAX_VALUE);
                    numeric(cmd,o,"duplication-ratio","-u",false,0,Double.MAX_VALUE);
                }
                cmd.add(input.toString());
            }
        }
        manifest.put("source_argv",cmd);
        process(cmd,log,log,timeout);
        if(call) {
            try(var lines=Files.lines(log)) {
                long nonfinite=lines.filter(s->s.contains("EstCov=inf")||s.contains("EstCov=nan")).count();
                if(nonfinite>0) warnings.add("WARNING. Upstream reported a nonfinite library coverage estimate for "+nonfinite+" read groups. Examine source.log and BAM coverage before interpreting the calls, especially on regional inputs.");
            }
        }
        boolean emitted=Files.isRegularFile(bcf);
        long records=0,passing=0;
        List<String> actual=List.of();
        if(!emitted) {
            if(!call||!noDiscovery(log)) throw new IOException("DELLY exited without the expected BCF or a completed no-variant diagnosis");
            warnings.add("WARNING. DELLY found zero "+type+" variants and completed without writing a BCF. Consult source.log, the analyzed region, read support and the discovery options before downstream analysis.");
        } else {
            Path ioLog=stage.resolve("bcf.log"),vcf=work.resolve("original.vcf");
            process(List.of(bcftools.toString(),"index","--force","--csi",bcf.toString()),ioLog,ioLog,timeout);
            process(List.of(bcftools.toString(),"view","--no-version","-Ov","-o",vcf.toString(),bcf.toString()),ioLog,ioLog,timeout);
            actual=sampleIds(bcftools,bcf,stage,timeout);
            if(expected!=null&&!new HashSet<>(actual).equals(new HashSet<>(expected))) throw new IOException("Output BCF sample names disagree with the inputs: "+actual);
            try(var lines=Files.newBufferedReader(vcf)) {
                for(String s;(s=lines.readLine())!=null;) {
                    if(s.startsWith("#"))continue;
                    String[] fields=s.split("\t",9);
                    if(fields.length<8)throw new IOException("Incomplete VCF record in original output");
                    records++;
                    if(fields[6].equals("PASS"))passing++;
                }
            }
            if(records==0) warnings.add("WARNING. The original "+command+" completed with an empty "+type+" BCF. Check site type, coordinates, filters and source.log before reusing it.");
        }
        try(var summary=VariantScoreAnalysis.output(work,"summary.tsv","operation","type","source_bcf_emitted","records","pass","samples")) {
            summary.printRecord(op,type,emitted,records,passing,String.join(",",actual));
        }
        manifest.put("sv_type",type);manifest.put("records",records);manifest.put("original_bcf_emitted",emitted);
        FollowupSupport.removeTree(stage);
    }
}
