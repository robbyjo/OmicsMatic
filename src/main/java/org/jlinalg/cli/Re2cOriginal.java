/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Runs the authors' RE2C v1.06 R driver and authentic calibration tables. */
final class Re2cOriginal {
    static final String HELP = """
        re2c original --input EFFECTS.tsv[.gz] --out NEW [--correlation MATRIX.tsv]
          Effects: marker ID followed by beta/standard-error pairs in study order (2 to 50 studies).
          Whitespace-delimited; an optional header starts with an ID label and named effect/SE columns.
          Use NA NA for missing studies. Provide harmonized effects on comparable scales.
          Correlation: headerless symmetric positive-definite matrix in the input study order.
          Default: independent studies. Each fitted subset needs a nonnegative mean correlation.
          --threads 1 --source /path/to/RE2C --rscript Rscript --r-library DIR --timeout-seconds 86400
          results.tsv preserves the original RE2Cp* and RE2Cp column labels. LSse is rounded variance.
          original/ contains direct source outputs. unreported.tsv lists rows without a usable result.
        """;
    private static final String PIN="67d2999bbb775e6a69748788ac01b7dfa60243be";
    private static final Map<String,String> SOURCES=Map.of(
        "R/runAnalysis.R","4a0c82175a84d3a698a40d8736dffbd5a7599c196f1c89d4c1aad1fae4621d57",
        "R/LS.R","95b9f68981f1eecb58cf55ce93e2c4503a99170c59f30309ab14ab2c46e1c7d5",
        "R/RE2C.R","04330988c587159da5a341329acd86c2f2118df95c9be8068d80c149d912c16d",
        "data/RE2C.RData","43860b3845ee5a35491810a134b68f4a708b050a429eea474d64484d7f2b392a",
        "data/versioninfo","e797d3db4e910bb1f8de6b5d1204dbd124fc5f8731456b5a62025bc7dbb715a4");
    private static final String[] FULL="rsID Nstudy LSs LSse LSp I2 Q Qp RE2Cs1 RE2Cs2 RE2Cp* RE2Cp".split(" ");
    private static final String[] COR="rsID Nstudy LSs LSse LSp RE2Cs1 RE2Cs2 RE2Cp* RE2Cp".split(" ");
    private static final Set<String> KEYS=Set.of("input","out","correlation","source","rscript","r-library","threads","timeout-seconds");
    private Re2cOriginal() {}

    static int run(String op,String[] args,PrintStream out,PrintStream err) {
        if(args.length==1&&args[0].equals("--help")){out.print(HELP);return 0;}
        try {
            if(!op.equals("original"))throw new IllegalArgumentException("Use re2c original");
            var opts=FollowupSupport.options(args,KEYS);
            return VariantScoreAnalysis.execute("RE2C",op,opts,out,err,(work,manifest,warnings)->analyze(opts,work,manifest,warnings));
        } catch(IllegalArgumentException ex){err.println("FAIL2. "+ex.getMessage()+". See re2c original --help.");return 2;}
    }
    static Path file(Path path,String option) throws IOException {
        Path p=path.toAbsolutePath().normalize();
        if(!Files.isRegularFile(p)||!Files.isReadable(p))throw new NoSuchFileException(option+" "+p);
        return p;
    }
    static void verifySource(Path src) throws IOException {
        for(var e:SOURCES.entrySet()){
            Path p=src.resolve(e.getKey());
            if(!Files.isRegularFile(p)||!FollowupSupport.hash(p).equals(e.getValue()))
                throw new VariantScoreAnalysis.Unavailable("Restore the original RE2C v1.06 file "+e.getKey()+" from cuelee/RE2C commit "+PIN+" and pass its directory with --source");
        }
    }
    record Observation(long index,String id,long mask,String[] pairs) {}
    private static boolean missing(String v){return v.equals("NA")||v.equals(".");}
    static Observation observation(String[] row,int n,long index) throws IOException {
        if(row.length!=1+2*n)throw new IOException("Row "+index+" has the wrong number of beta/SE pairs");
        long mask=0;List<String> present=new ArrayList<>();
        for(int i=0;i<n;i++){
            String b=row[2*i+1],s=row[2*i+2];
            if(missing(b)&&missing(s))continue;
            if(missing(b)||missing(s))throw new IOException("Use NA NA for a missing study at row "+index+", study "+(i+1));
            FollowupSupport.finite(b,"beta at row "+index);
            if(FollowupSupport.finite(s,"SE at row "+index)<=0)throw new IOException("SE must be positive at row "+index+", study "+(i+1));
            mask|=1L<<i;present.add(b);present.add(s);
        }
        return new Observation(index,row[0],mask,present.toArray(String[]::new));
    }
    static double[][] correlation(Path file,int n) throws IOException {
        if(file==null){
            double[][] identity=new double[n][n];
            for(int i=0;i<n;i++)identity[i][i]=1;
            return identity;
        }
        try {
            double[][] matrix=Re2cCorrelation.read(file);
            if(matrix.length!=n)throw new IOException("Correlation must be a headerless "+n+" by "+n+" matrix in study order");
            new Re2cCorrelation(matrix);
            return matrix;
        } catch(IllegalArgumentException ex){
            throw new IOException("Invalid sampling correlation: "+ex.getMessage(),ex);
        }
    }
    static boolean subset(Path path,double[][] a,long mask) throws IOException {
        double sum=0;int pairs=0;boolean identity=true;
        try(var w=Files.newBufferedWriter(path)){
            for(int i=0;i<a.length;i++)if((mask&(1L<<i))!=0){
                var row=new StringJoiner("\t");
                for(int j=0;j<a.length;j++)if((mask&(1L<<j))!=0){
                    row.add(Double.toString(a[i][j]));
                    if(j<i){sum+=a[i][j];pairs++;if(a[i][j]!=0)identity=false;}
                }
                w.write(row.toString());w.newLine();
            }
        }
        if(pairs==0||sum/pairs<0||sum/pairs>=1)throw new IOException("The original correction table requires mean off-diagonal correlation in [0,1) for the retained studies");
        return identity;
    }
    record Runtime(String r,Path src,String lib,int threads,long deadline) {}
    static int execute(Runtime rt,List<String> arguments,Path log) throws Exception {
        var cmd=new ArrayList<>(List.of(rt.r(),"--vanilla"));cmd.addAll(arguments);
        var pb=new ProcessBuilder(cmd).directory(log.getParent().toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        if(rt.lib()!=null)pb.environment().put("R_LIBS_USER",rt.lib());
        Process p;
        try{p=pb.start();}catch(IOException e){throw new VariantScoreAnalysis.Unavailable("Install R and select its Rscript executable with --rscript");}
        try {
            if(!p.waitFor(Math.max(0,rt.deadline()-System.nanoTime()),TimeUnit.NANOSECONDS))
                throw new IOException("RE2C exceeded --timeout-seconds. Increase the limit or analyze a smaller input");
            return p.exitValue();
        } finally {
            if(p.isAlive()){p.descendants().forEach(ProcessHandle::destroyForcibly);p.destroyForcibly();p.waitFor();}
        }
    }
    private static Map<Long,String[]> runGroup(Runtime rt,Path dest,List<Observation> rows,double[][] corr,long mask) throws Exception {
        Files.createDirectories(dest);Path effects=dest.resolve("effects.tsv"),cm=dest.resolve("correlation.tsv");
        boolean identity=subset(cm,corr,mask);
        try(var w=Files.newBufferedWriter(effects)){
            for(var row:rows){w.write("r"+row.index()+"\t"+String.join("\t",row.pairs()));w.newLine();}
        }
        Path prefix=dest.resolve("upstream"),log=dest.resolve("upstream.log"),console=dest.resolve("console.log");
        int code=execute(rt,List.of(rt.src().resolve("R/runAnalysis.R").toString(),rt.src().toString(),effects.toString(),prefix.toString(),cm.toString(),log.toString(),""+rt.threads()),console);
        if(code!=0)throw new IOException("Original R driver exited "+code+" in "+dest.getFileName()+". Verify covariance, effect scale and mvtnorm installation");
        Map<Long,String[]> values=new HashMap<>();String[] expected=identity?FULL:COR;Set<Long> ids=new HashSet<>();for(var row:rows)ids.add(row.index());
        Path product=dest.resolve("upstream.txt");
        if(!Files.isRegularFile(product))throw new IOException("Original R driver omitted its output table");
        try(var reader=Files.newBufferedReader(product)){
            String head=reader.readLine();if(head==null||!Arrays.equals(head.trim().split("\\s+"),expected))throw new IOException("Unexpected original RE2C output header");
            for(String line;(line=reader.readLine())!=null;){
                String[] v=line.trim().split("\\s+");
                if(v.length!=expected.length||!v[0].matches("r[0-9]+"))throw new IOException("Malformed original result row");
                long id=Long.parseLong(v[0].substring(1));
                if(!ids.contains(id)||values.containsKey(id)||Integer.parseInt(v[1])!=Long.bitCount(mask))throw new IOException("Mismatched original RE2C result row or study count");
                for(int k=2;k<v.length;k++){
                    double num=FollowupSupport.finite(v[k],"original "+expected[k]+" at row "+id);
                    if(Set.of("LSp","Qp","RE2Cp","RE2Cp*").contains(expected[k])&&(num<0||num>1))throw new IOException("Original probability outside [0,1] at row "+id);
                }
                String[] normalized=new String[FULL.length];
                Arrays.fill(normalized,"NA");
                for(int k=0;k<expected.length;k++)normalized[Arrays.asList(FULL).indexOf(expected[k])]=v[k];
                values.put(id,normalized);
            }
        }
        return values;
    }
    private static void analyze(Map<String,String> opts,Path work,Map<String,Object> manifest,List<String>warnings) throws Exception {
        Path input=file(Path.of(FollowupSupport.required(opts,"input")),"--input");
        Path corr=opts.containsKey("correlation")?file(Path.of(opts.get("correlation")),"--correlation"):null;
        Path src=Path.of(opts.getOrDefault("source",Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","re2c","1.06").toString())).toAbsolutePath().normalize();
        verifySource(src);
        String lib=opts.get("r-library");
        if(lib!=null){lib=Path.of(lib).toAbsolutePath().normalize().toString();if(!Files.isDirectory(Path.of(lib)))throw new NoSuchFileException("--r-library "+lib);}
        String r=opts.getOrDefault("rscript","Rscript");
        if(r.contains("/")||r.contains("\\"))r=Path.of(r).toAbsolutePath().normalize().toString();
        int threads=FollowupSupport.integer(opts,"threads",1,1,Integer.MAX_VALUE);
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        var rt=new Runtime(r,src,lib,threads,System.nanoTime()+TimeUnit.SECONDS.toNanos(timeout));
        Path env=work.getParent().resolve("runtime.log");
        String check="if(!requireNamespace('mvtnorm',quietly=TRUE)) quit(status=42); cat(R.version.string,'; mvtnorm',as.character(packageVersion('mvtnorm')))";
        int rc=execute(rt,List.of("-e",check),env);
        if(rc!=0)throw new VariantScoreAnalysis.Unavailable("Rscript must load mvtnorm. Install mvtnorm with install.packages('mvtnorm') and select the matching --r-library. See runtime.log");
        manifest.put("source_commit",PIN);manifest.put("calibration_sha256",SOURCES.get("data/RE2C.RData"));manifest.put("input_sha256",FollowupSupport.hash(input));
        if(corr!=null)manifest.put("correlation_sha256",FollowupSupport.hash(corr));
        manifest.put("threads",threads);manifest.put("runtime",Files.readString(env).strip());
        Path original=Files.createDirectory(work.resolve("original"));
        long total=0,reported=0,insufficient=0,omitted=0,partial=0;int batch=0,n=0;double[][] matrix=null;
        warnings.add("WARNING. RE2C v1.06 labels its rounded fixed-effect variance LSse. For a standard error use the square root of the unrounded variance from an independent covariance calculation. RE2Cp* and RE2Cp retain their original driver header and order.");
        try(var in=FollowupSupport.textReader(input);var out=Files.newBufferedWriter(work.resolve("results.tsv"));
            var exclusions=VariantScoreAnalysis.output(work,"unreported.tsv","input_row","id","studies","reason");
            var key=VariantScoreAnalysis.output(work,"row-map.tsv","input_row","id","retained_studies")){
            FollowupSupport.row(out,FULL);boolean eof=false;
            while(!eof){
                List<Observation> rows=new ArrayList<>();
                while(rows.size()<10000){
                    String line=in.readLine();if(line==null){eof=true;break;}if(line.isBlank())continue;
                    String[] fields=line.trim().split("\\s+");
                    if(n==0){
                        n=(fields.length-1)/2;if(n<2||n>50||fields.length!=2*n+1)throw new IOException("Supply 2 through 50 studies with paired beta and SE columns");
                        matrix=correlation(corr,n);
                        if(Re2cCli.header(fields))continue;
                    }
                    rows.add(observation(fields,n,++total));
                }
                Map<Long,List<Observation>> groups=new LinkedHashMap<>();
                for(var row:rows){
                    int k=Long.bitCount(row.mask());var present=new StringJoiner(",");
                    for(int i=0;i<n;i++)if((row.mask()&(1L<<i))!=0)present.add(""+(i+1));
                    key.printRecord(row.index(),row.id(),present);
                    if(k>=2)groups.computeIfAbsent(row.mask(),ignored->new ArrayList<>()).add(row);
                    if(k>=2&&k<n)partial++;
                }
                Map<Long,String[]> fitted=new HashMap<>();
                for(var group:groups.entrySet()){
                    Path dest=original.resolve(String.format(Locale.ROOT,"batch-%05d-studies-%x",batch,group.getKey()));
                    fitted.putAll(runGroup(rt,dest,group.getValue(),matrix,group.getKey()));
                }
                for(var row:rows){
                    String[] data=fitted.get(row.index());int k=Long.bitCount(row.mask());
                    if(data!=null){data[0]=row.id();FollowupSupport.row(out,data);reported++;}
                    else {
                        if(k<2)insufficient++;else omitted++;
                        exclusions.printRecord(row.index(),row.id(),k,k<2?"fewer_than_two_studies":"upstream_omitted_after_warning_or_error");
                    }
                }
                batch++;
            }
        }
        if(total==0)throw new IOException("The input contains no observations");
        if(partial>0)warnings.add("WARNING. "+partial+" partial-study rows were run through the original driver with their observed columns and matching correlation submatrix. Its direct NA branch concatenates output fields. See row-map.tsv.");
        if(insufficient>0)warnings.add("WARNING. "+insufficient+" rows have fewer than two studies with a beta and positive SE. Provide another study or inspect unreported.tsv.");
        if(omitted>0)warnings.add("WARNING. The original R driver omitted "+omitted+" rows after numerical warnings or errors. Review unreported.tsv and original/*/console.log and check the effect scales and covariance.");
        if(reported==0)warnings.add("WARNING. No RE2C results were reportable. See unreported.tsv before using this run.");
        manifest.put("rows",total);manifest.put("reported",reported);manifest.put("fewer_than_two",insufficient);manifest.put("omitted_by_source",omitted);manifest.put("partial_study_rows",partial);
    }
}
