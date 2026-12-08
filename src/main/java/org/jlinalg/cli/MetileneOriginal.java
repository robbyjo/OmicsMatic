/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Local execution of the released metilene differential methylation engine. */
final class MetileneOriginal {
    static final String HELP = """
        metilene original-discover|original-cpg --matrix TABLE[.gz] --group-a PREFIX --group-b PREFIX --out NEW
        metilene original-regions --matrix TABLE[.gz] --group-a PREFIX --group-b PREFIX --regions BED[.gz] --out NEW
          --adjust bonferroni|bh --min-cpgs N --min-diff 0..1 --max-distance BP --max-segment N
          --min-a N --min-b N --seed N --valley 0..1 --threads N --executable FILE --timeout-seconds N
          Matrix: chromosome, one-based CpG position, observed methylation fractions in [0,1].
          Original 0.2-8 selects sample columns by case-sensitive prefix. Supply a different prefix for each group.
          Output: original.tsv (all source rows), results.tsv (eligible rows), source.log. Region mode also writes region-eligibility.tsv.
        """;
    private static final Set<String> OPTIONS=Set.of("out","matrix","group-a","group-b","adjust","min-cpgs","min-diff","max-distance","max-segment",
            "min-a","min-b","seed","valley","threads","executable","timeout-seconds","regions");
    private static final String HEADER="chrom\tstart\tend\tqvalue\tmean_diff\tnum_cpg\tp_mwu\tp_2dks\tmean_a\tmean_b";
    private static final java.util.regex.Pattern DECIMAL=java.util.regex.Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private MetileneOriginal() {}

    static int run(String op,String[] args,PrintStream out,PrintStream err) {
        if(args.length==1 && args[0].equals("--help")) { out.print(HELP); return 0; }
        try {
            int mode=switch(op) {case "original-discover" -> 1;case "original-regions" -> 2;case "original-cpg" -> 3;
                default -> throw new IllegalArgumentException("Unknown original metilene operation "+op);};
            Map<String,String> options=FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("metilene",op,options,out,err,(work,m,w)->analyze(mode,options,work,m,w));
        } catch(IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See metilene --help."); return 2;
        }
    }

    static final class Input {
        final Map<String,Integer> order=new LinkedHashMap<>();
        int a,b,unmatched;
        final Set<String> absentBedContigs=new LinkedHashSet<>();
        final Set<String> emptyBed=new HashSet<>();
        long absentBedRows;
        long rows,missing,exponential,fullyObserved,groupWithoutValues,overlappingBed;
    }

    static Input stageMatrix(Path file,Path stage,String a,String b) throws IOException {
        if(a.isBlank()||b.isBlank()||a.startsWith(b)||b.startsWith(a)||a.startsWith("-")||b.startsWith("-"))
            throw new IOException("Supply distinct nonempty group prefixes. Neither may be a prefix of the other or start with a dash");
        Input data=new Input();
        try(var in=FollowupSupport.textReader(file);var out=Files.newBufferedWriter(stage)) {
            String header=in.readLine();if(header==null) throw new IOException("The methylation matrix is empty");
            String[] names=header.split("\t",-1);
            if(names.length<4) throw new IOException("The matrix requires two coordinate fields and both groups of sample columns");
            for(int i=2;i<names.length;i++) {
                if(names[i].startsWith(a)) data.a++;
                else if(names[i].startsWith(b)) data.b++;
                else data.unmatched++;
            }
            if(data.a==0||data.b==0) throw new IOException("No sample columns have one or both supplied group prefixes");
            out.write(header);out.newLine();
            String lastChrom=null;int last=0;
            for(String line;(line=in.readLine())!=null;) {
                String[] f=line.split("\t",-1);
                if(f.length!=names.length || f[0].isBlank()) throw new IOException("Incomplete matrix row "+(data.rows+1));
                if(!f[0].equals(lastChrom)) {
                    if(data.order.putIfAbsent(f[0],data.order.size())!=null) throw new IOException("Matrix revisits chromosome "+f[0]);
                    lastChrom=f[0];last=0;
                }
                int pos=Integer.parseInt(f[1]);
                if(pos<=last) throw new IOException("The matrix must contain unique, strictly increasing one-based CpG positions on each chromosome");
                last=pos;data.rows++;
                int observedA=0, observedB=0;
                for(int i=2;i<f.length;i++) {
                    String v=f[i].strip();
                    if(v.isEmpty()) throw new IOException("Empty sample field at matrix row "+(data.rows)+", column "+(i+1)+". Replace blank cells with NA. The original tokenizer can shift subsequent samples.");
                    if(v.equals(".")||v.equals("-")||v.equalsIgnoreCase("NA")||v.equalsIgnoreCase("NaN")) { data.missing++; continue; }
                    double n;
                    try {n=Double.parseDouble(v);} catch(NumberFormatException ex){throw new IOException("Invalid methylation fraction at matrix row "+data.rows+", column "+(i+1));}
                    if(!Double.isFinite(n)||n<0||n>1) throw new IOException("Methylation fractions must be finite and in [0,1] at matrix row "+data.rows);
                    if(!DECIMAL.matcher(v).matches()) throw new IOException("Expected decimal methylation fractions");
                    if(v.indexOf('e')>=0 || v.indexOf('E')>=0) { data.exponential++; continue; }
                    if(names[i].startsWith(a)) observedA++;
                    if(names[i].startsWith(b)) observedB++;
                }
                if(observedA==data.a && observedB==data.b) data.fullyObserved++;
                if(observedA==0 || observedB==0) data.groupWithoutValues++;
                out.write(line);out.newLine();
            }
        }
        if(data.rows==0) throw new IOException("No CpG rows below the sample header");
        return data;
    }

    static long stageRegions(Path path,Path stage,Input input) throws IOException {
        int lastRepresented=-1,lastStart=-1,lastEnd=-1;
        String current=null;
        Set<String> seen=new HashSet<>();
        long rows=0;
        try(var in=FollowupSupport.textReader(path);var out=Files.newBufferedWriter(stage)) {
            for(String line;(line=in.readLine())!=null;) {
                if(line.isBlank()||line.startsWith("#")||line.startsWith("track ")||line.startsWith("browser ")) continue;
                String[] f=line.split("\t",-1);
                if(f.length<3 || f[0].isBlank()) throw new IOException("Expected tab-delimited BED coordinates");
                Integer ordinal=input.order.get(f[0]);
                if(!f[0].equals(current)) {
                    if(!seen.add(f[0]) || ordinal!=null && ordinal<=lastRepresented)
                        throw new IOException("BED contigs must stay in one block each and follow matrix order where represented");
                    if(ordinal!=null) lastRepresented=ordinal;
                    current=f[0];lastStart=-1;lastEnd=-1;
                }
                int start,end;
                try {
                    start=Integer.parseInt(f[1]);end=Integer.parseInt(f[2]);
                } catch(NumberFormatException ex) {
                    throw new IOException("BED start and end must be ordinary decimal integers at interval "+(rows+1)+". Write 18000000 instead of 1.8e+07.");
                }
                if(start<0||end<=start||start<lastStart)
                    throw new IOException("BED must contain nonempty intervals sorted by start within each chromosome");
                if(start<lastEnd) input.overlappingBed++;
                if(ordinal==null) {input.absentBedContigs.add(f[0]);input.absentBedRows++;}
                lastEnd=Math.max(lastEnd,end);lastStart=start;
                out.write(f[0]+"\t"+f[1]+"\t"+f[2]);out.newLine();rows++;
            }
        }
        if(rows==0) throw new IOException("No regions below the BED header");
        return rows;
    }

    static void findEmptyRegions(Path matrix,Path regions,Input input) throws IOException {
        try(var data=Files.newBufferedReader(matrix);var bed=Files.newBufferedReader(regions)) {
            data.readLine();
            String line=data.readLine();
            String[] site=line==null ? null : line.split("\t",3);
            for(String region;(region=bed.readLine())!=null;) {
                String[] f=region.split("\t");
                int start=Integer.parseInt(f[1]),end=Integer.parseInt(f[2]);
                Integer target=input.order.get(f[0]);
                if(target!=null) {
                    // Monotone BED starts permit one forward scan, including overlapping targets.
                    while(site!=null && (input.order.get(site[0])<target ||
                            site[0].equals(f[0]) && Integer.parseInt(site[1])<=start)) {
                        line=data.readLine();site=line==null ? null : line.split("\t",3);
                    }
                }
                if(target==null || site==null || !site[0].equals(f[0]) || Integer.parseInt(site[1])>end)
                    input.emptyBed.add(f[0]+"\t"+start+"\t"+end);
            }
        }
    }

    private static Path file(String value) throws IOException {
        Path p=Path.of(value).toAbsolutePath().normalize();if(!Files.isRegularFile(p)) throw new NoSuchFileException(p.toString()); return p;
    }
    private static Path executable(Map<String,String> options) throws IOException {
        String value=options.get("executable");
        Path local=Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","metilene","0.2-8","bin","metilene");
        if(value==null && Files.isExecutable(local)) return local;
        if(value==null) value="metilene";
        if(Path.of(value).isAbsolute()||value.contains("/")||value.contains("\\")) {
            Path p=Path.of(value).toAbsolutePath();if(Files.isRegularFile(p)&&Files.isExecutable(p)) return p;
        } else {
            for(String dir:System.getenv().getOrDefault("PATH","").split(java.util.regex.Pattern.quote(File.pathSeparator))) {
                if(dir.isBlank()) continue;
                Path p=Path.of(dir).resolve(value);if(Files.isRegularFile(p)&&Files.isExecutable(p)) return p.toAbsolutePath();
            }
        }
        throw new VariantScoreAnalysis.Unavailable("Install metilene 0.2-8 or supply its Linux executable with --executable");
    }

    private static void execute(List<String> args,Path work,Path stdout,Path stderr,int seconds,boolean help) throws Exception {
        Process process=new ProcessBuilder(args).directory(work.toFile()).redirectOutput(stdout.toFile()).redirectError(stderr.toFile()).start();
        try {
            if(!process.waitFor(seconds,TimeUnit.SECONDS)) {
                stop(process);throw new IOException("metilene exceeded --timeout-seconds; increase the timeout or reduce the input");
            }
        } catch(InterruptedException ex) {stop(process);throw ex;}
        if(process.exitValue()!=0 && !help) {
            String tail;try(var lines=Files.lines(stderr)){tail=lines.filter(x->!x.isBlank()).reduce((a,b)->b).orElse("review input parameters");}
            throw new IOException("Original metilene exited "+process.exitValue()+": "+tail);
        }
    }
    private static void stop(Process process) {
        var children=process.descendants().toList();process.destroyForcibly();for(var child:children) if(child.isAlive()) child.destroyForcibly();
    }
    private static void integer(Map<String,String> opt,List<String> cmd,String key,String flag,int min,int max) {
        if(opt.containsKey(key)) cmd.addAll(List.of(flag,Integer.toString(FollowupSupport.integer(opt,key,min,min,max))));
    }
    private static void fraction(Map<String,String> opt,List<String> cmd,String key,String flag) throws IOException {
        if(!opt.containsKey(key)) return;
        double n=FollowupSupport.number(opt,key,0);
        if(n<0||n>1) throw new IOException("--"+key+" must be within [0,1]");
        cmd.addAll(List.of(flag,Double.toString(n)));
    }

    private static void analyze(int mode,Map<String,String> opt,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        work=work.toAbsolutePath();
        Path matrix=file(FollowupSupport.required(opt,"matrix")),staged=work.resolve("source-input.tsv");
        String a=opt.getOrDefault("group-a","g1"),b=opt.getOrDefault("group-b","g2");
        Input data=stageMatrix(matrix,staged,a,b);
        if(data.groupWithoutValues>0) warnings.add("WARNING. "+data.groupWithoutValues+" matrix rows lack an observed value in one or both groups. Check sample coverage.");
        if(data.unmatched>0) warnings.add("WARNING. "+data.unmatched+" sample columns match neither group prefix. Verify the header and group labels.");
        if(data.exponential>0) warnings.add("WARNING. metilene 0.2-8 interprets "+data.exponential+" scientific-notation fractions as missing. Use ordinary decimal notation to include the measured values.");
        if((mode==2)!=opt.containsKey("regions")) throw new IOException("Supply --regions BED for original-regions only");
        Path bed=null;
        if(mode==2) {
            bed=file(opt.get("regions"));manifest.put("region_count",stageRegions(bed,work.resolve("source-regions.bed"),data));
            findEmptyRegions(staged,work.resolve("source-regions.bed"),data);
            manifest.put("distinct_bed_intervals_without_matrix_cpg",data.emptyBed.size());
            manifest.put("regions_sha256",FollowupSupport.hash(bed));
            manifest.put("bed_intervals_on_absent_contigs",data.absentBedRows);
            manifest.put("bed_contigs_absent_from_matrix",new ArrayList<>(data.absentBedContigs));
            if(data.absentBedRows>0) warnings.add("WARNING. "+data.absentBedRows+" BED intervals span "+data.absentBedContigs.size()+" contigs absent from the matrix. All original intervals were passed through. Check coverage and the source test count before interpreting these targets.");
            if(data.overlappingBed>0) warnings.add("WARNING. "+data.overlappingBed+" BED regions overlap an earlier interval. metilene scans sites sequentially; test overlapping sets separately to include all their CpGs.");
        }
        Path exe=executable(opt);
        String executableSha=FollowupSupport.hash(exe);
        if(mode==1 && !executableSha.equals("41d56a10b8c6330df1cf56ad19a9e8e70be98d5b70c7305a6a504fc21892c026"))
            warnings.add("WARNING. De novo segmentation in metilene 0.2-8 varies across binary builds. To reproduce the original 64-bit Linux segmentation, set --executable to metilene_linux64 from the authors\u0027 0.2-8 archive. The manifest records the executable digest.");
        int timeout=FollowupSupport.integer(opt,"timeout-seconds",7200,1,604800);
        Path info=work.resolve("version.txt"),errors=work.resolve("version.stderr");
        execute(List.of(exe.toString(),"--help"),work,info,errors,Math.min(timeout,30),true);
        String version=Files.readString(info)+"\n"+Files.readString(errors);
        if(!version.matches("(?s).*\\[VERSION\\]\\s+0\\.2-8\\s+.*"))
            throw new VariantScoreAnalysis.Unavailable("Expected the original metilene 0.2-8 help banner; verify the executable and its runtime dependencies");
        List<String> cmd=new ArrayList<>(List.of(exe.toString(),"-a",a,"-b",b,"-f",Integer.toString(mode)));
        String adjust=opt.getOrDefault("adjust","bonferroni");
        String correction=switch(adjust) { case "bonferroni" -> "1"; case "bh" -> "2"; default -> throw new IOException("--adjust must be bonferroni or bh"); };
        cmd.addAll(List.of("-c",correction));
        integer(opt,cmd,"max-distance","-M",1,Integer.MAX_VALUE);integer(opt,cmd,"min-cpgs","-m",1,Integer.MAX_VALUE);
        if(opt.containsKey("max-segment")&&!opt.get("max-segment").equals("-1")) integer(opt,cmd,"max-segment","-G",1,Integer.MAX_VALUE);
        integer(opt,cmd,"min-a","-X",1,data.a);integer(opt,cmd,"min-b","-Y",1,data.b);
        integer(opt,cmd,"threads","-t",1,128);integer(opt,cmd,"seed","-s",0,Integer.MAX_VALUE);
        fraction(opt,cmd,"min-diff","-d");fraction(opt,cmd,"valley","-v");
        if(bed!=null) cmd.addAll(List.of("-B",work.resolve("source-regions.bed").toString()));
        cmd.add(staged.toString());
        Path raw=work.resolve("original.tsv"),log=work.resolve("source.log");
        execute(cmd,work,raw,log,timeout,false);
        long tests=-1;
        try(var lines=Files.newBufferedReader(log)) {for(String s;(s=lines.readLine())!=null;) {
            if(s.startsWith("Number of Tests:")) tests=Long.parseLong(s.substring(s.indexOf(':')+1).strip());
        }}
        if(tests<0) throw new IOException("The source did not report a completed test family; review the input and parameters");
        long[] stats=export(mode,raw,work.resolve("results.tsv"),data);
        if(stats[0]==0) warnings.add("WARNING. metilene reported no results after "+tests+" tests. Inspect group coverage, region boundaries and effect threshold.");
        if(stats[2]>0) warnings.add("WARNING. "+stats[2]+" original region rows are unreportable. Inspect region-eligibility.tsv for the source row and reason. Use results.tsv for eligible findings; original.tsv retains every source row, including empty-region sentinels.");
        if(stats[1]>0) warnings.add("WARNING. "+stats[1]+" rows contain original nonfinite values. Inspect original.tsv before reporting significance.");
        Files.delete(staged);if(bed!=null) Files.delete(work.resolve("source-regions.bed"));
        manifest.put("source_version","0.2-8");manifest.put("executable_sha256",executableSha);manifest.put("matrix_sha256",FollowupSupport.hash(matrix));
        manifest.put("source_argv",cmd);manifest.put("group_a_samples",data.a);manifest.put("group_b_samples",data.b);manifest.put("input_sites",data.rows);
        manifest.put("missing_cells",data.missing);manifest.put("scientific_notation_cells",data.exponential);
        manifest.put("complete_group_rows",data.fullyObserved);manifest.put("rows_lacking_a_group",data.groupWithoutValues);
        manifest.put("adjustment",adjust);manifest.put("corrected_test",mode==3?"Mann-Whitney U":"two-dimensional KS");
        manifest.put("source_number_of_tests",tests);manifest.put("reported_rows",stats[0]);
        manifest.put("eligible_scientific_rows",stats[0]-stats[2]);manifest.put("unreportable_region_rows",stats[2]);
    }

    static long[] export(int mode,Path source,Path target,Input data) throws IOException {
        long rows=0,nonfinite=0,unreportable=0;
        try(var in=Files.newBufferedReader(source);var out=Files.newBufferedWriter(target);
            var eligibility=mode==2 ? Files.newBufferedWriter(target.resolveSibling("region-eligibility.tsv")) : null) {
            out.write(HEADER);out.newLine();
            if(eligibility!=null) {eligibility.write("source_row\tchrom\tstart\tend\treported_cpgs\tstatus\treason");eligibility.newLine();}
            for(String line;(line=in.readLine())!=null;) {
                String[] f=line.split("\t",-1);
                if(f.length!=10 || !data.order.containsKey(f[0]) && !(mode==2 && data.absentBedContigs.contains(f[0])))
                    throw new IOException("Invalid source output contig or column count");
                int start=Integer.parseInt(f[1]),end=Integer.parseInt(f[2]),count=Integer.parseInt(f[5]);
                if(start<0||end<=start||count<0||count==0 && mode!=2||mode==3 && (end!=start+1||count!=1||!f[7].equals(".")))
                    throw new IOException("Invalid source coordinate, CpG count or DMC layout");
                boolean missing=false;
                for(int j:new int[]{3,4,6,7,8,9}) {
                    if(mode==3&&j==7) continue;
                    if(Set.of("nan","+nan","-nan","inf","+inf","-inf").contains(f[j].toLowerCase(Locale.ROOT))) {missing=true;continue;}
                    double n=Double.parseDouble(f[j]);
                    if(mode==2 && count==0 && (j==6||j==7) && n==2) continue;
                    if(!Double.isFinite(n)||n<(j==4?-1:0)||n>1) throw new IOException("Out-of-range value in source results, field "+(j+1));
                }
                rows++;if(missing) nonfinite++;
                String reason="";
                if(eligibility!=null) {
                    if(data.emptyBed.contains(f[0]+"\t"+start+"\t"+end)) reason="no_input_cpg_in_bed_interval";
                    else if(count==0) reason="source_reported_zero_cpgs";
                    else if(missing) reason="nonfinite_source_statistic";
                    eligibility.write(rows+"\t"+f[0]+"\t"+start+"\t"+end+"\t"+count+"\t"+
                            (reason.isEmpty()?"eligible":"unreportable")+"\t"+reason);
                    eligibility.newLine();
                }
                if(!reason.isEmpty()) {unreportable++;continue;}
                out.write(line);out.newLine();
            }
        }
        return new long[]{rows,nonfinite,unreportable};
    }
}
