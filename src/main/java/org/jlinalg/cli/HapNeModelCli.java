/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.apache.commons.math3.distribution.ChiSquaredDistribution;
import org.jlinalg.hapne.HapNeHistory;
import org.jlinalg.hapne.HapNeIbdModel;
import org.jlinalg.hapne.HapNeRegions;
import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Source-scale demographic predictions and fitted diagnostics for independent chromosome-arm histograms. */
final class HapNeModelCli {
    private HapNeModelCli() {}
    static final String HELP = """
            hapne-ibd predict --histograms DIR --sample-size DIPLOIDS --history HISTORY.tsv --out NEW
                [--representation intervals|exponential] [--sigma2 VALUE]
            hapne-ibd fit-constant --histograms DIR --sample-size DIPLOIDS --out NEW
            hapne-ibd fit-history --histograms DIR --sample-size DIPLOIDS --history INITIAL_KNOTS.tsv --sigma2 VALUE --out NEW
                [--max-evaluations 2000]
            Shared options: [--build grch37|grch38 | --regions TSV] [--min-cm 2] [--max-cm 50] [--trim-cm 0]
                [--filter-regions true|false] [--dispersion empirical|poisson] [--age-samples FILE]
            Histograms: headerless NAME.ibd.hist rows left_M, right_M, count. Regions: NAME, LENGTH (cM).
            History: generation, ne_haploid (positive reciprocal coalescence rate). See docs/literature/hapne-ibd/MODEL.md.
            """;
    private record Arm(String name,double cm) {}
    private record Bins(double[] edges,double[] count) {}
    private record Epochs(double[] t,double[] n) {}
    private static final class Empty extends IOException {
        private static final long serialVersionUID=1L;
        Empty(String message){super(message);}
    }

    static int run(String[] args,PrintStream out,PrintStream err) {
        try {
            String op=args[0];
            Set<String> keys=new HashSet<>(Set.of("out","sample-size","histograms","regions","build","min-cm","max-cm",
                    "trim-cm","age-samples","dispersion","filter-regions"));
            if (!op.equals("fit-constant")) keys.addAll(Set.of("history","sigma2"));
            if (op.equals("predict")) keys.add("representation");
            if (op.equals("fit-history")) keys.add("max-evaluations");
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            int[] code={0};
            FollowupSupport.transaction(opts,"hapne-ibd-"+op,(dir,manifest)->{
                var warnings=new ArrayList<String>();
                Path stage=Files.createDirectory(dir.resolve("work"));
                var published=new ArrayList<Path>();
                try {
                    execute(op,opts,stage,warnings,manifest);
                    try(var paths=Files.list(stage)) {
                        for(Path path:paths.toList()) published.add(Files.move(path,dir.resolve(path.getFileName())));
                    }
                } catch(NoSuchFileException | Empty e) {
                    code[0]=3; warnings.add("SKIP3. "+e.getMessage()+" Supply the required histograms or a supported length range and rerun with a new --out.");
                } catch(Exception e) {
                    code[0]=2; warnings.add("FAIL2. "+e.getMessage()+" Check arm lengths, sample count, history knots and optimization settings. Retry with a new --out.");
                } finally {
                    if(code[0]!=0) for(Path path:published)Files.deleteIfExists(path);
                    FollowupSupport.removeTree(stage);
                }
                manifest.put("analysis_status",code[0]==3?"skipped":code[0]==2?"failed":warnings.isEmpty()?"completed":"completed-with-warnings");
                manifest.put("warnings",warnings);Files.write(dir.resolve("WARNINGS.txt"),warnings);
                for(String msg:warnings)err.println("WARNING: "+msg);
            });
            if(code[0]==0)out.println("HapNe-IBD demographic model complete.");
            return code[0];
        } catch(Exception e) {
            err.println("FAIL2. "+e.getMessage()+" Supply the required options and a fresh --out.");return 2;
        }
    }

    private static double number(String raw,String label) throws IOException {
        try {double v=Double.parseDouble(raw);if(Double.isFinite(v))return v;}
        catch(NumberFormatException ignored) {}
        throw new IOException("Invalid "+label+" value '"+raw+"'.");
    }
    private static Path input(String name)throws IOException {
        Path file=Path.of(name);
        if(!Files.isRegularFile(file))throw new NoSuchFileException(file.toString());
        return file;
    }
    private static List<String[]> table(Path file,String... required)throws IOException {
        var result=new ArrayList<String[]>();
        try(var r=FollowupSupport.textReader(file)) {
            String line=r.readLine();if(line==null)throw new IOException("Empty "+file.getFileName());
            var names=List.of(line.split("\t",-1));
            if(new HashSet<>(names).size()!=names.size())throw new IOException("Repeated table column.");
            int[] indices=new int[required.length];
            for(int i=0;i<indices.length;i++){
                indices[i]=names.indexOf(required[i]);if(indices[i]<0)throw new IOException("Missing "+required[i]+" column.");
            }
            while((line=r.readLine())!=null) {
                String[] raw=line.split("\t",-1),selected=new String[indices.length];
                if(raw.length!=names.size())throw new IOException("Ragged row in "+file.getFileName());
                for(int i=0;i<indices.length;i++)selected[i]=raw[indices[i]];
                result.add(selected);
            }
        }
        return result;
    }
    private static List<Arm> regions(Map<String,String> o,Map<String,Object> manifest)throws IOException {
        var result=new ArrayList<Arm>();
        if(o.containsKey("regions")) {
            if(o.containsKey("build"))throw new IOException("Choose one of --build or --regions.");
            Path path=input(o.get("regions"));manifest.put("regions_sha256",FollowupSupport.hash(path));
            for(String[] row:table(path,"NAME","LENGTH"))result.add(new Arm(row[0],number(row[1],"LENGTH")));
        } else {
            String build=o.getOrDefault("build","grch37");manifest.put("genome_build",build);
            for(var row:HapNeRegions.read(build))result.add(new Arm(row.name(),row.lengthCm()));
        }
        var names=new HashSet<String>();
        for(Arm arm:result) if(!(arm.cm>0)||arm.name.isBlank()||arm.name.contains("/")||arm.name.contains("\\")||
                arm.name.equals(".")||arm.name.equals("..")||!names.add(arm.name))
            throw new IOException("Expected distinct chromosome-arm names and positive lengths.");
        if(result.isEmpty())throw new Empty("No chromosome arms are listed.");
        return result;
    }

    private static Bins histogram(Path file)throws IOException {
        var edges=new ArrayList<Double>();var count=new ArrayList<Double>();
        try(var reader=FollowupSupport.textReader(file)) {
            String line;
            while((line=reader.readLine())!=null) {
                String[] fields=line.split("\t",-1);
                if(fields.length!=3)throw new IOException("Expected three tab-separated histogram fields in "+file.getFileName());
                double l=number(fields[0],"left_M"),r=number(fields[1],"right_M"),c=number(fields[2],"count");
                if(!(l>0&&r>l)||c!=Math.rint(c)||c<0||!edges.isEmpty()&&Double.compare(edges.get(edges.size()-1),l)!=0)
                    throw new IOException("Invalid count or discontinuous histogram boundary in "+file.getFileName());
                if(edges.isEmpty())edges.add(l);
                edges.add(r);count.add(c);
            }
        }
        if(count.isEmpty())throw new Empty("No segment bins in "+file.getFileName()+".");
        return new Bins(edges.stream().mapToDouble(Double::doubleValue).toArray(),count.stream().mapToDouble(Double::doubleValue).toArray());
    }
    private static int lastObserved(double[][] y,int[] ix,int lo,int hi)throws Empty {
        for(int j=hi-1;j>=lo;j--)for(int i:ix)if(y[i][j]>0)return j+1;
        throw new Empty("No observed IBD segments in the chosen length and arm range.");
    }
    private static int[] filter(double[][] counts,double[] length,int[] ix,int lo,int hi,double trim)throws IOException {
        for(int pass=0;pass<2;pass++) {
            if(ix.length<3)break;
            int n=ix.length;
            double[] total=new double[hi-lo];double span=0;
            for(int i:ix){
                double L=length[i]-2*trim;
                if(!(L>0))throw new IOException("Original jackknife filter requires positive doubly trimmed arm lengths.");
                span+=L;for(int j=lo;j<hi;j++)total[j-lo]+=counts[i][j];
            }
            var keep=new ArrayList<Integer>();
            var chi=new ChiSquaredDistribution(hi-lo);
            for(int held:ix) {
                double sse=0;
                for(int j=lo;j<hi;j++) {
                    double mean=0,var=0;int k=0;
                    for(int i:ix)if(i!=held){
                        double mu=total[j-lo]*(length[i]-2*trim)/span;
                        double z=(counts[i][j]-mu)/Math.sqrt(mu);
                        k++;double delta=z-mean;mean+=delta/k;var+=delta*(z-mean);
                    }
                    double mu=total[j-lo]*(length[held]-2*trim)/span;
                    double z=(counts[held][j]-mu)/Math.sqrt(mu)/Math.sqrt(var/(k-1));
                    sse+=z*z;
                }
                double cdf=Double.isNaN(sse)?Double.NaN:Double.isInfinite(sse)?1:chi.cumulativeProbability(sse);
                if(!(Math.min(cdf,1-cdf)<1e-12))keep.add(held);
            }
            ix=keep.stream().mapToInt(Integer::intValue).toArray();
            if(ix.length==0)throw new Empty("All arms failed the original regional count filter.");
        }
        return ix;
    }

    private static void execute(String op,Map<String,String> o,Path dest,List<String> warnings,Map<String,Object> manifest)throws Exception {
        int size=Integer.parseInt(FollowupSupport.required(o,"sample-size"));
        if(size<1)throw new IOException("--sample-size must be a positive diploid sample count.");
        Path hist=Path.of(FollowupSupport.required(o,"histograms"));
        if(!Files.isDirectory(hist))throw new NoSuchFileException("Histogram directory "+hist);
        List<Arm> arms=regions(o,manifest);
        double trim=FollowupSupport.number(o,"trim-cm",0)/100;
        double min=FollowupSupport.number(o,"min-cm",2)/100,max=FollowupSupport.number(o,"max-cm",50)/100;
        if(trim<0||min<=0||max<min)throw new IOException("Choose a nonnegative trim and positive ordered cM limits.");
        if(o.containsKey("age-samples")){
            input(o.get("age-samples"));warnings.add("HapNe 1.20240807 disables IBD sample-age offsets. This analysis treats samples as contemporaneous.");
        }
        double[] edges=null,length=new double[arms.size()];double[][] all=new double[arms.size()][];
        Map<String,String> hashes=new LinkedHashMap<>();
        for(int i=0;i<arms.size();i++) {
            Arm arm=arms.get(i);Path file=hist.resolve(arm.name+".ibd.hist");
            if(!Files.isRegularFile(file))file=input(file+".gz");
            Bins h=histogram(file);hashes.put(arm.name,FollowupSupport.hash(file));
            if(edges==null)edges=h.edges;
            if(!Arrays.equals(edges,h.edges))throw new IOException("Histogram edges differ for "+arm.name);
            length[i]=arm.cm/100-2*trim;
            if(!(length[i]>0))throw new IOException("Trimming exhausts region "+arm.name);
            all[i]=h.count;
        }
        manifest.put("histogram_sha256",hashes);Objects.requireNonNull(edges);
        int lo=0,hi=edges.length-1;
        while(lo<hi && edges[lo]<min)lo++;
        if(lo==hi)throw new Empty("No histogram starts at or above the minimum cM cutoff.");
        for(int j=lo;j<hi;j++)if(edges[j+1]>=max){hi=j+1;break;}
        int[] ix=java.util.stream.IntStream.range(0,arms.size()).toArray();
        hi=lastObserved(all,ix,lo,hi);
        if(FollowupSupport.bool(o,"filter-regions",true))ix=filter(all,length,ix,lo,hi,trim);
        hi=lastObserved(all,ix,lo,hi);
        if(ix.length!=arms.size())warnings.add("The original jackknife filter retained "+ix.length+" of "+arms.size()+" arms. Inspect regions.tsv and sensitivity to --filter-regions.");
        String dispersion=o.getOrDefault("dispersion","empirical");
        if(!Set.of("empirical","poisson").contains(dispersion))throw new IOException("Choose empirical or poisson dispersion.");
        double[] e=Arrays.copyOfRange(edges,lo,hi+1),L=new double[ix.length];
        double[][] y=new double[ix.length][];
        for(int i=0;i<ix.length;i++){L[i]=length[ix[i]];y[i]=Arrays.copyOfRange(all[ix[i]],lo,hi);}
        double[] phi;
        if(dispersion.equals("empirical"))phi=HapNeIbdModel.dispersion(y,L);
        else{phi=new double[hi-lo];Arrays.fill(phi,1);}
        double[] t,ne;HapNeHistory history;HapNeIbdModel.Evaluation evaluation;double penalty=0;int evals=0;
        String style=o.getOrDefault("representation","intervals");double sigma2=FollowupSupport.number(o,"sigma2",1);
        if(op.equals("fit-constant")) {
            var fit=HapNeIbdModel.constant(y,L,e,size,phi);ne=fit.ne();t=new double[]{0};
            evaluation=fit.model();evals=fit.evaluations();history=new HapNeHistory(t,ne);
        } else {
            Path file=input(FollowupSupport.required(o,"history"));manifest.put("history_sha256",FollowupSupport.hash(file));
            List<String[]> rows=table(file,"generation","ne_haploid");t=new double[rows.size()];ne=new double[t.length];
            for(int i=0;i<t.length;i++){t[i]=number(rows.get(i)[0],"generation");ne[i]=number(rows.get(i)[1],"ne_haploid");}
            var raw=new HapNeHistory(t,ne);
            if(raw.clipped()>0)warnings.add(raw.clipped()+" population sizes were clipped to the archived [100, 100000000] range.");
            ne=raw.sizes();
            if(op.equals("fit-history")) {
                if(!o.containsKey("sigma2"))throw new IOException("Supply --sigma2 for a fixed-knot penalized fit.");
                var fit=HapNeIbdModel.fitHistory(y,L,e,size,phi,t,ne,sigma2,FollowupSupport.integer(o,"max-evaluations",2000,2,1000000));
                ne=fit.ne();history=HapNeHistory.exponential(t,ne);penalty=fit.penalty();evaluation=fit.model();evals=fit.evaluations();style="exponential";
            } else {
                if(!Set.of("intervals","exponential").contains(style))throw new IOException("Choose intervals or exponential representation.");
                history=style.equals("intervals")?raw:HapNeHistory.exponential(t,ne);
                if(o.containsKey("sigma2"))penalty=HapNeIbdModel.penalty(t,Arrays.stream(ne).map(Math::log).toArray(),sigma2);
                evaluation=HapNeIbdModel.evaluate(y,L,e,size,phi,history);
            }
        }
        try(var w=Files.newBufferedWriter(dest.resolve("predictions.tsv"))) {
            w.write("region\tleft_M\tright_M\tobserved\texpected\tphi2\tresidual\n");
            for(int i=0;i<ix.length;i++)for(int j=0;j<e.length-1;j++)
                line(w,arms.get(ix[i]).name,e[j],e[j+1],(long)y[i][j],evaluation.expected()[i][j],phi[j],evaluation.residual()[i][j]);
        }
        try(var w=Files.newBufferedWriter(dest.resolve("regions.tsv"))) {
            w.write("region\ttrimmed_length_M\tselected\n");
            for(int i=0;i<arms.size();i++)line(w,arms.get(i).name,length[i],Arrays.binarySearch(ix,i)>=0);
        }
        try(var w=Files.newBufferedWriter(dest.resolve("history.tsv"))) {
            w.write("generation\tne_haploid\n");for(int i=0;i<t.length;i++)line(w,t[i],ne[i]);
        }
        try(var w=Files.newBufferedWriter(dest.resolve("summary.tsv"))) {
            w.write("samples\thaplotype_pairs\tregions\tbins\tquasi_log_likelihood\tpenalty\tpenalized_loss\tevaluations\n");
            line(w,size,((long)size*2)*(size-.5),ix.length,e.length-1,-evaluation.loss(),penalty,evaluation.loss()+penalty,evals);
        }
        manifest.put("history_representation",style);manifest.put("dispersion",dispersion);
        manifest.put("working_epochs",history.starts().length);
    }
    private static void line(BufferedWriter w,Object... cols)throws IOException {
        for(int i=0;i<cols.length;i++){if(i>0)w.write('\t');w.write(cols[i].toString());}w.newLine();
    }
}
