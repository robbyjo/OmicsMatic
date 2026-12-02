/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.CodingErrorAction;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.gwas.GctbPosteriorSamples;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete R-eigen populations and source float posterior projection; no Bayesian refit. */
final class GctbWorkflowAudit {
    private GctbWorkflowAudit() { }
    record Snp(String id,String chromosome,String position,String a1,String a2,float frequency,String block) { }
    record Summary(String[] raw,boolean flip) { }
    record Population(List<Snp> snps,List<Summary> summary,int blocks,long eigenCells,long ldCells,long numericCoercions) { }
    static void require(boolean condition,String message)throws IOException {if(!condition)throw new IOException(message);}
    static final class Rows implements AutoCloseable {
        private final Reader reader;private final int maximum;private boolean eof;long rows;
        Rows(Path file,GctbWorkflowData.Request r)throws IOException {
            pin(file,r.limits().member(),()->{});maximum=r.limits().line();
            reader=new BufferedReader(new InputStreamReader(Files.newInputStream(file,LinkOption.NOFOLLOW_LINKS),StandardCharsets.UTF_8.newDecoder().onMalformedInput(CodingErrorAction.REPORT).onUnmappableCharacter(CodingErrorAction.REPORT)));
        }
        String next()throws IOException {
            if(eof)return null;var line=new StringBuilder();
            for(int c=reader.read();;c=reader.read()){
                if(c==-1){eof=true;if(line.isEmpty())return null;break;}
                if(c=='\n')break;
                require(line.length()<maximum,"Whole text row capacity exceeded; no row truncation");line.append((char)c);
            }
            if(!line.isEmpty()&&line.charAt(line.length()-1)=='\r')line.setLength(line.length()-1);
            require(line.indexOf("\r")<0,"Bare CR is outside the qualified text profile");rows++;return line.toString();
        }
        String[] tokens(int count)throws IOException {
            String value=next();if(value==null)return null;String[] fields=fields(value);require(fields.length==count,"Wrong complete row width at row "+rows);return fields;
        }
        public void close()throws IOException {reader.close();}
    }
    static String[] fields(String value){return value.isBlank()?new String[0]:value.strip().split("[ \\t]+");}
    static int positiveInt(String value)throws IOException {try{int n=Integer.parseInt(value);require(n>0,"Positive original integer required");return n;}catch(NumberFormatException bad){throw new IOException("Invalid original integer",bad);}}
    static int index(String value)throws IOException {try{int n=Integer.parseInt(value);require(n>=0,"Nonnegative original index required");return n;}catch(NumberFormatException bad){throw new IOException("Invalid original index",bad);}}
    static float finiteFloat(String token)throws IOException {
        try{float v=Float.parseFloat(token);require(Float.isFinite(v),"Nonfinite original value retained as failure, never repaired: "+token);return v;}
        catch(NumberFormatException bad){throw new IOException("Invalid original float: "+token,bad);}
    }
    static double finiteDouble(String token)throws IOException {
        try{double v=Double.parseDouble(token);require(Double.isFinite(v),"Nonfinite fitted output; no result admitted: "+token);return v;}
        catch(NumberFormatException bad){throw new IOException("Invalid fitted numeric token: "+token,bad);}
    }
    static Population population(Path root,GctbWorkflowData.Request r)throws IOException {
        var snps=new ArrayList<Snp>();var ids=new HashMap<String,Integer>();Path ld=root.resolve("inputs/ld");
        try(var rows=new Rows(ld.resolve("snp.info"),r)){
            require(Arrays.equals(rows.tokens(10),fields("Chrom ID Index GenPos PhysPos A1 A2 A1Freq N Block")),"Original eigen SNP-info header differs");String[] f;
            while((f=rows.tokens(10))!=null){
                require(snps.size()<r.limits().snps(),"Whole reference SNP capacity exceeded");require(index(f[2])==snps.size(),"Original LD SNP index/order differs");positiveInt(f[0]);positiveInt(f[4]);positiveInt(f[9]);
                require(!f[5].equals(f[6]),"LD alleles are identical");finiteFloat(f[3]);float af=finiteFloat(f[7]);require(af>0&&af<1&&finiteFloat(f[8])>0,"Original reference frequency/sample-size domain differs");
                require(ids.put(f[1],snps.size())==null,"Duplicate LD ID outside qualified complete-input profile");snps.add(new Snp(f[1],f[0],f[4],f[5],f[6],af,f[9]));
            }
        }
        require(!snps.isEmpty(),"Empty complete reference");int covered=0,blocks=0;long eigenCells=0,ldCells=0;var expectedNames=new TreeSet<String>(List.of("snp.info","ldm.info"));
        try(var rows=new Rows(ld.resolve("ldm.info"),r)){
            require(Arrays.equals(rows.tokens(7),fields("Block Chrom StartSnpIdx StartSnpID EndSnpIdx EndSnpID NumSnps")),"Original LD-block header differs");String[] f;var seen=new HashSet<String>();
            while((f=rows.tokens(7))!=null){
                positiveInt(f[0]);int first=index(f[2]),last=index(f[4]),n=positiveInt(f[6]);
                require(seen.add(f[0])&&first==covered&&last>=first&&(long)last-first+1==n&&last<snps.size(),"Whole LD block partition differs");
                require(snps.get(first).id().equals(f[3])&&snps.get(last).id().equals(f[5]),"LD block endpoints do not bind to all SNPs");
                for(int i=first;i<=last;i++)require(snps.get(i).block().equals(f[0])&&snps.get(i).chromosome().equals(f[1]),"LD block membership differs");
                String base="block"+f[0];Path eigen=ld.resolve(base+".eigen.bin");expectedNames.add(eigen.getFileName().toString());
                try(var in=binary(eigen,r)){
                    int ns=leInt(in),rank=leInt(in);float sum=leFloat(in),cutoff=leFloat(in);
                    require(ns==n&&rank>0&&rank<=n&&Float.isFinite(sum)&&sum>0&&Float.isFinite(cutoff)&&cutoff>0&&cutoff<=1,"Original eigen header domain/partition differs");
                    long cells=Math.addExact(rank,Math.multiplyExact((long)n,rank));eigenCells=Math.addExact(eigenCells,cells);require(eigenCells<=r.limits().cells(),"Complete eigen cell capacity exceeded");
                    require(Files.size(eigen)==16+4*cells,"Complete eigen file size differs");
                    for(int j=0;j<rank;j++)require(leFloat(in)>0,"Original retained eigenvalue is not positive");
                    for(int j=0;j<rank;j++){double norm=0;for(int i=0;i<n;i++){float v=leFloat(in);norm+=(double)v*v;}require(Math.abs(norm-1)<=0.001,"Original eigenvector norm differs; no normalization performed");}
                    require(in.read()==-1,"Excess original eigen bytes");
                }
                Path matrix=ld.resolve(base+".ldm.bin");
                if(Files.exists(matrix,LinkOption.NOFOLLOW_LINKS)){
                    expectedNames.add(matrix.getFileName().toString());long cells=Math.multiplyExact((long)n,n);ldCells=Math.addExact(ldCells,cells);
                    require(Math.addExact(eigenCells,ldCells)<=r.limits().cells(),"Whole reference matrix capacity exceeded");require(Files.size(matrix)==4*cells,"Complete original dense LD size differs");
                    try(var in=binary(matrix,r)){for(long i=0;i<cells;i++)leFloat(in);require(in.read()==-1,"Excess LD bytes");}
                }
                covered=last+1;blocks++;
            }
        }
        require(covered==snps.size()&&blocks>0,"LD blocks do not cover every original SNP");require(Math.addExact(eigenCells,ldCells)<=r.limits().cells(),"Complete reference matrix cell capacity exceeded");
        try(var files=Files.list(ld)){require(files.map(p->p.getFileName().toString()).collect(java.util.stream.Collectors.toCollection(TreeSet::new)).equals(expectedNames),"Unsupported extra/nested reference members; no ignored input files");}
        var summary=new ArrayList<Summary>(Collections.nCopies(snps.size(),null));long coercions=0,lines=0;
        try(var rows=new Rows(root.resolve("inputs/summary.ma"),r)){
            // Original readGwasSummaryFile discards the header and reads positional fields.
            require(rows.tokens(8)!=null,"Missing complete positional summary header");String[] f;
            while((f=rows.tokens(8))!=null){
                require(++lines<=r.limits().snps(),"Whole summary SNP capacity exceeded");Integer i=ids.get(f[0]);
                require(i!=null&&summary.get(i)==null,"Summary includes an unknown/duplicate ID; complete one-to-one population required");Snp s=snps.get(i);
                boolean same=f[1].equals(s.a1())&&f[2].equals(s.a2()),flip=f[1].equals(s.a2())&&f[2].equals(s.a1());require(same||flip,"Inconsistent summary/reference alleles; no repair");
                float[] v=new float[5];for(int j=0;j<5;j++){var value=GctbSourceNumbers.atof(f[j+3]);v[j]=value.value();if(value.discardedOrUnrecognizedText()){coercions++;require(r.allowNumericCoercions(),"Original atof would discard/unrecognize numeric text; explicit permission required");}require(Float.isFinite(v[j]),"Nonfinite summary conversion; raw tokens remain captured");}
                require(v[0]>0&&v[0]<1&&v[1]!=-999&&v[2]>0&&v[3]>=0&&v[3]<=1&&v[4]>0,"Summary domain outside qualified complete finite profile");summary.set(i,new Summary(f,flip));
            }
        }
        if(lines!=snps.size())throw new GctbWorkflowRuntime.Unavailable("Low-rank workflow requires every LD SNP in the supplied effective summary. Run the permitted original --impute-summary step explicitly when appropriate, retain its original and imputed files, then retry NEW output; no Java padding or implicit imputation.");
        require(summary.stream().noneMatch(Objects::isNull),"Missing effective summary SNPs");
        return new Population(List.copyOf(snps),List.copyOf(summary),blocks,eigenCells,ldCells,coercions);
    }
    static DataInputStream binary(Path file,GctbWorkflowData.Request r)throws IOException {pin(file,r.limits().member(),()->{});return new DataInputStream(new BufferedInputStream(Files.newInputStream(file,LinkOption.NOFOLLOW_LINKS)));}
    static int leInt(DataInputStream in)throws IOException {return Integer.reverseBytes(in.readInt());}
    static float leFloat(DataInputStream in)throws IOException {float f=Float.intBitsToFloat(leInt(in));require(Float.isFinite(f),"Nonfinite original binary reference value; no repair");return f;}
    static void preflight(Path root,GctbWorkflowData.Request r)throws IOException {population(root,r);}
    private static final class Lines implements AutoCloseable {
        private final BufferedWriter output;private final BufferedReader expected;
        Lines(Path file,boolean write)throws IOException {
            output=write?Files.newBufferedWriter(file,StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW):null;
            expected=write?null:Files.newBufferedReader(file,StandardCharsets.UTF_8);
        }
        void add(Object value)throws IOException {String line=NextflowJson.json(value);if(output!=null){output.write(line);output.newLine();}else require(line.equals(expected.readLine()),"Saved complete native row differs");}
        public void close()throws IOException {if(output!=null)output.close();if(expected!=null)try{require(expected.readLine()==null,"Excess native audit row");}finally{expected.close();}}
    }
    private static double printed(String token,double value,int decimals)throws IOException {
        require(Double.isFinite(value),"Nonfinite native posterior moment; no result admitted");double observed=finiteDouble(token),error=Math.abs(observed-value);
        require(error<=0.50001*Math.pow(10,-decimals)+2*Math.ulp(value),"Original final printed value differs from native float projection: "+token+" vs "+value);return error;
    }
    static void audit(Path root,GctbWorkflowData.Request r,boolean write)throws IOException {
        GctbWorkflowData.inputsUnchanged(root,r);Population p=population(root,r);Path work=root.resolve("source/worker"),nativeDir=root.resolve("native");
        if(write)Files.createDirectory(nativeDir);
        String stdout=utf8(bytes(work.resolve("stdout.log"),(int)Math.min(Integer.MAX_VALUE-1L,r.limits().member()))),stderr=utf8(bytes(work.resolve("stderr.log"),(int)Math.min(Integer.MAX_VALUE-1L,r.limits().member())));
        require(stderr.isBlank()&&!stdout.contains("Error:")&&!stdout.contains("ERROR:")&&!stdout.matches("(?s).*\\b(?:nan|NaN|inf)\\b.*")&&stdout.contains("MCMC cycles completed.")&&stdout.contains("Analysis finished:"),"Original reported an error/nonfinite state or incomplete chain even if exit code is zero; inspect every original trace");
        require(stdout.contains(p.snps().size()+" matched SNPs in the GWAS summary data (in total "+p.snps().size()+" SNPs).")&&stdout.contains(p.snps().size()+" SNPs on "),"Original matching count differs from complete captured population");
        require(!stdout.contains("Restarting MCMC"),"Automatic robust restart has not been separately qualified; attempt retained without admission");
        var expected=new TreeSet<String>(List.of("stdout.log","stderr.log","result.snpRes","result.parRes","result.mcmcsamples/SnpEffects.mcmcsamples.bin",
            "result.mcmcsamples/CoreParameters.mcmcsamples.txt","result.mcmcsamples/BlockGenVar.mcmcsamples.txt","result.mcmcsamples/BlockResVar.mcmcsamples.txt","result.mcmcsamples/CovEffects.mcmcsamples.txt"));
        var actual=new TreeSet<String>();try(var paths=Files.walk(work)){for(Path f:paths.filter(q->Files.isRegularFile(q,LinkOption.NOFOLLOW_LINKS)).toList())actual.add(work.relativize(f).toString().replace('\\','/'));}
        require(actual.equals(expected),"Original scientific file population differs; unqualified files are not omitted: "+actual);
        var samples=GctbPosteriorSamples.read(work.resolve("result.mcmcsamples/SnpEffects.mcmcsamples.bin"),r.chain(),r.burn(),r.thin(),new GctbPosteriorSamples.Limits(r.limits().member(),r.limits().cells(),r.limits().records(),r.limits().snps()));
        require(samples.columns()==p.snps().size(),"Whole posterior column/SNP binding differs");float[] sd=samples.standardDeviations();double maxError=0;long negativeZero=0;
        try(var source=new Rows(work.resolve("result.snpRes"),r);var ledger=new Lines(nativeDir.resolve("variants.jsonl"),write);var input=new Lines(nativeDir.resolve("summary.jsonl"),write)){
            require(Arrays.equals(source.tokens(11),fields("Id Name Chrom Position A1 A2 A1Frq A1Effect SE PIP LastSampleEff")),"Original SNP-result header differs");
            for(int i=0;i<p.snps().size();i++){
                Snp s=p.snps().get(i);Summary summary=p.summary().get(i);String[] f=source.tokens(11);require(f!=null&&positiveInt(f[0])==i+1&&f[1].equals(s.id())&&f[2].equals(s.chromosome())&&f[3].equals(s.position()),"Final SNP ID/position/order differs");
                String a1=summary.flip()?s.a2():s.a1(),a2=summary.flip()?s.a1():s.a2();require(f[4].equals(a1)&&f[5].equals(a2),"Final original alleles differ");
                float divisor=(float)Math.sqrt(2.0*s.frequency()*(1.0-s.frequency()));float mean=(summary.flip()?-samples.mean()[i]:samples.mean()[i])/divisor;
                float se=sd[i]/divisor,last=(summary.flip()?-samples.lastSample()[i]:samples.lastSample()[i])/divisor;double af=summary.flip()?1.0-s.frequency():s.frequency();
                double[] values={af,mean,se,samples.nonzeroProbability()[i],last};for(int j=0;j<5;j++)maxError=Math.max(maxError,printed(f[j+6],values[j],j==3?8:6));
                require(values[2]>=0&&values[3]>=0&&values[3]<=1.000001,"Fitted SE/PIP domain differs");if(f[10].startsWith("-")&&finiteDouble(f[10])==0)negativeZero++;
                input.add(Map.of("index",i,"ld_id",s.id(),"raw_effective_summary_tokens",List.of(summary.raw()),"original_flip",summary.flip()));
                ledger.add(Map.of("index",i,"raw_original_result_tokens",List.of(f),"native_a1_frequency",af,"native_mean",(double)mean,"native_se",(double)se,"native_empirical_pip",(double)samples.nonzeroProbability()[i],"native_last_sample",(double)last,"dense_zero_sign_recoverable",samples.lastSample()[i]!=0));
            }
            require(source.next()==null,"Excess final SNP-result rows");
        }
        long parameterCells=trace(work.resolve("result.mcmcsamples/CoreParameters.mcmcsamples.txt"),r,10,true,p.snps().size());
        parameterCells+=trace(work.resolve("result.mcmcsamples/BlockGenVar.mcmcsamples.txt"),r,p.blocks(),false,0);
        parameterCells+=trace(work.resolve("result.mcmcsamples/BlockResVar.mcmcsamples.txt"),r,p.blocks(),false,0);
        parameterCells+=trace(work.resolve("result.mcmcsamples/CovEffects.mcmcsamples.txt"),r,0,false,0);
        try(var rows=new Rows(work.resolve("result.parRes"),r)){
            require(Arrays.equals(rows.tokens(2),fields("Mean SD")),"Original parameter-result header differs");String[] f;var labels=new ArrayList<String>();
            while((f=rows.tokens(3))!=null){labels.add(f[0]);finiteDouble(f[1]);require(finiteDouble(f[2])>=0,"Negative original parameter SD");}
            require(labels.equals(List.of("NumSnp1","NumSnp2","NumSnp3","NumSnp4","NumSnp5","SigmaSq","ResVar","GenVar","hsq")),"Original parameter-result population differs");
        }
        var result=new LinkedHashMap<String,Object>();result.put("status","PASS_COMPLETE_ORIGINAL_R_EIGEN_NATIVE_PROJECTION");result.put("snps",p.snps().size());result.put("blocks",p.blocks());
        result.put("eigen_cells",p.eigenCells());result.put("optional_dense_ld_cells",p.ldCells());result.put("source_atof_coercions",p.numericCoercions());result.put("sample_cells",(long)samples.sampledRows()*samples.columns());result.put("stored_sample_records",samples.storedRecords());result.put("full_iteration_parameter_cells",parameterCells);result.put("final_numeric_values",5L*p.snps().size());result.put("maximum_final_printed_error",maxError);result.put("original_last_sample_negative_zero_tokens",negativeZero);
        result.put("external_original_summary_retained",r.originalSummary()!=null);result.put("external_summary_preparation_authenticated",false);result.put("original_bayesian_model_refit_by_native_audit",false);result.put("parameter_summary_independently_recomputed",false);
        result.put("scope","Every effective-summary/LD/eigen value, complete iteration trace and final SNP row scanned; native float sparse moments project all five final numeric fields within original decimal precision. Optional original-summary provenance is byte captured, not interpreted or authenticated. Original parameter summaries are finite/shape checked, not independently refitted. Dense omitted signed zero is unrecoverable; raw final tokens retained. Hashes establish integrity, not execution authentication or original source-to-binary equivalence. No historical author recipe, convergence, biological validation or whole-family admission.");
        if(write)writeJson(nativeDir.resolve("SUMMARY.json"),result);else GctbWorkflowRuntime.same(json(nativeDir.resolve("SUMMARY.json"),4_194_304),result,"Native complete audit summary differs");
        GctbWorkflowData.inputsUnchanged(root,r);
    }
    private static long trace(Path file,GctbWorkflowData.Request r,int width,boolean core,int snps)throws IOException {
        require((long)width*r.chain()<=r.limits().cells(),"Whole iteration trace cell capacity exceeded");
        try(var rows=new Rows(file,r)){
            if(core)require(Arrays.equals(rows.tokens(10),fields("NumSnp1 NumSnp2 NumSnp3 NumSnp4 NumSnp5 NnzSnp SigmaSq ResVar GenVar hsq")),"Complete core trace labels differ");
            for(int row=0;row<r.chain();row++){
                String[] f=rows.tokens(width);require(f!=null,"Original parameter trace ended before the complete chain");
                double sum=0;for(int j=0;j<width;j++){double v=finiteDouble(f[j]);require(v>=0,"Negative original variance/count trace");if(core&&j<5){require(v==Math.rint(v),"Nonintegral original mixture count");sum+=v;}}
                if(core)require(sum==snps&&finiteDouble(f[5])==snps-finiteDouble(f[0])&&finiteDouble(f[6])>0&&finiteDouble(f[7])>0,"Original core mixture/variance population differs");
            }
            require(rows.next()==null,"Excess original parameter iterations");return (long)width*r.chain();
        }
    }
}
