/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import io.jhdf.HdfFile;
import io.jhdf.api.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** R031. Two-group CpG region calls on an aligned camel HDF5 index and sample files. */
final class CamelCli {
    private CamelCli() {}
    private static final String REVISION="d0f9119102f32c4a55558a62e0797ee9aff26fab";
    private static final String[] COLUMNS={"chrom","start","stop","n","core_diff"};
    record Sample(String id,boolean isCase,Pin file) {}
    record Options(int coverage,int sites,double difference,double caseRange,double controlRange) {}
    record Run(int start,int end,int significant) {}
    record Call(Run span,double difference,double caseRange,double controlRange) {}
    record Result(double cap,double lower,double upper,long masked,List<Call> calls) {}

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                    camel dmr --index INDEX.h5 --samples FILE.tsv --out NEW
                        [--min-cov 5] [--min-cpg 5] [--min-diff 0.2]
                        [--max-case-range FRACTION] [--max-control-range FRACTION]
                    Sample TSV columns sample, group (case or control), file (camel HDF5).
                    Supply chromosomes 1-22 and X on the same index. Sign is control minus case.
                    dmrs.tsv contains the original calls. selected.tsv applies optional range checks.
                    SKIP3 restore missing inputs. FAIL2 inspect counts, tail support and index alignment.
                    See docs/literature/camel.md for endpoint conventions and the study sensitivity.""");
            return 0;
        }
        try {
            if (!args[0].equals("dmr")) throw new IOException("Select dmr");
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("samples","index","min-cov","min-cpg","min-diff","max-case-range","max-control-range","out"));
            return VariantScoreAnalysis.execute("camel","dmr",opts,out,err,
                    (dir,m,w)->execute(opts,dir,m,w));
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See camel --help.");
            return 2;
        }
    }

    static double limit(Map<String,String> opts,String key,String fallback) throws IOException {
        double v=number(opts.getOrDefault(key,fallback),key);
        if (v<0 || v>1) throw new IOException("Use a fraction in [0,1] for "+key);
        return v;
    }

    static List<Sample> samples(Path table,Pin index) throws IOException {
        List<Sample> all=new ArrayList<>();
        Set<String> ids=new HashSet<>();
        try (var csv=open(table,"sample","group","file")) {
            for (var row:csv) {
                String name=field(row,"sample");
                if (!ids.add(name)) throw new IOException("Duplicate sample "+name);
                boolean isCase=switch(field(row,"group")) {
                    case "control" -> false;
                    case "case" -> true;
                    default -> throw new IOException("Use case or control for "+name);
                };
                Pin file=Pin.read(table.getParent().resolve(field(row,"file")).normalize());
                if (Files.isSameFile(file.path(),index.path())) throw new IOException("Index reused as sample "+name);
                for (Sample existing:all) if (Files.isSameFile(file.path(),existing.file.path()))
                    throw new IOException("Sample file already used by "+existing.id);
                all.add(new Sample(name,isCase,file));
            }
        }
        if (all.stream().noneMatch(Sample::isCase) || all.stream().allMatch(Sample::isCase))
            throw new IOException("Provide both case and control samples");
        all.sort(Comparator.comparing(Sample::isCase).reversed());
        return all;
    }

    private static Dataset dataset(HdfFile h,String chrom,String key) throws IOException {
        Node branch=h.getChildren().get(chrom);
        if (!(branch instanceof Group group) || branch.isLink()
                || !(group.getChildren().get(key) instanceof Dataset data) || data.isLink())
            throw new IOException("Expected local dataset /"+chrom+"/"+key+" in "+h.getName());
        return data;
    }

    private static int[] positions(Pin index,String chrom) throws IOException {
        try (var h=new HdfFile(index.path())) {
            Dataset data=dataset(h,chrom,"cpg_positions");
            if (data.getDimensions().length!=1 || !(data.getDataFlat() instanceof int[] pos) || pos.length<3)
                throw new IOException("Supply a one-dimensional int32 camel index on "+chrom+" with at least 3 CpGs");
            for (int i=0;i<pos.length;i++) if (pos[i]<0 || (i>0 && pos[i]<=pos[i-1]))
                throw new IOException("Check index order and duplicates on "+chrom);
            return pos;
        }
    }

    // The pinned call.py writes signed int32 counts in four columns. Sum in long arithmetic.
    static double[] fractions(int[] raw,boolean[] mask,int minCov) throws IOException {
        if (raw.length!=4L*mask.length) throw new IOException("Check the four methylation count columns");
        double[] y=new double[mask.length];
        for (int i=0;i<y.length;i++) {
            int k=4*i;
            int c=raw[k],t=raw[k+1],g=raw[k+2],a=raw[k+3];
            if ((c|t|g|a)<0) throw new IOException("Negative count at index row "+(i+1));
            long meth=(long)c+g,total=meth+t+a;
            mask[i]|=total<minCov;
            y[i]=total==0 ? 0 : (double)meth/total;
        }
        return y;
    }

    private static double[] values(Sample s,String chrom,boolean[] mask,int coverage) throws IOException {
        try (var h=new HdfFile(s.file.path())) {
            Dataset data=dataset(h,chrom,"methylation");
            if (!Arrays.equals(data.getDimensions(),new int[]{mask.length,4})
                    || !(data.getDataFlat() instanceof int[] raw))
                throw new IOException("Use matching N by 4 int32 counts for "+s.id+" on "+chrom);
            return fractions(raw,mask,coverage);
        }
    }

    static double percentile(double[] sorted,double p) {
        double rank=(sorted.length-1)*p;
        int i=(int)rank;
        double lo=sorted[i],hi=sorted[Math.min(i+1,sorted.length-1)],a=rank-i;
        // Match the two interpolation directions used by NumPy's linear percentile.
        return a<.5 ? lo+(hi-lo)*a : hi-(hi-lo)*(1-a);
    }

    private static double mean(double[][] y,int i,int from,int to) {
        double sum=0;
        for (int j=from;j<to;j++) sum+=y[j][i];
        return sum/(to-from);
    }
    private static double variance(double[][] y,int i,int from,int to,double avg) {
        double sum=0;
        for (int j=from;j<to;j++) {
            double d=y[j][i]-avg;
            sum+=d*d;
        }
        return sum/(to-from);
    }

    static List<Run> runs(double[] t,double threshold,boolean upper,String chrom) throws IOException {
        var list=new ArrayList<Run>();
        int first=-1,last=-1,count=0;
        for (int i=0;i<t.length;i++) {
            if (upper ? t[i]<=threshold : t[i]>=threshold) continue;
            if (i==0) throw new IOException("Inconsistent camel run boundaries on "+chrom+
                    ". Check a one-sided t distribution and use the complete index");
            if (last<0 || i-last>3) {
                if (last>=0) list.add(new Run(first,last+1,count));
                first=i;
                count=0;
            }
            count++;
            last=i;
        }
        // The reference clears from the last extreme CpG onward, including that CpG.
        if (last>first) list.add(new Run(first,last,count-1));
        if (list.isEmpty()) throw new IOException("No usable "+(upper?"upper":"lower")+
                " tail on "+chrom+". Check coverage and contrast. camel 0.4.7 cannot evaluate an empty run list");
        return list;
    }

    static double range(double[][] y,boolean[] mask,Run span,int from,int to) {
        double lo=1,hi=0;
        for (int j=from;j<to;j++) {
            double s=0;
            int n=0;
            for (int i=span.start;i<span.end;i++) if (!mask[i]) {
                s+=y[j][i];
                n++;
            }
            if (n==0) return Double.NaN;
            lo=Math.min(lo,s/n);
            hi=Math.max(hi,s/n);
        }
        return hi-lo;
    }

    // y contains one chromosome, case rows first. As in camel, masking replaces fractions in place.
    static Result analyze(double[][] y,int cases,boolean[] mask,Options opts,String chrom) throws IOException {
        int n=mask.length,controls=y.length-cases;
        double[] t=new double[n],omega=new double[n],core=new double[n],weight=new double[n];
        long masked=0;
        double numerator=0,denominator=0;
        for (int i=0;i<n;i++) {
            if (mask[i]) {
                masked++;
                for (var sample:y) sample[i]=0;
            }
            double a=mean(y,i,0,cases),b=mean(y,i,cases,y.length);
            t[i]=b-a;
            omega[i]=Math.sqrt((cases*variance(y,i,0,cases,a)
                    +controls*variance(y,i,cases,y.length,b))/y.length);
            double sd=Math.sqrt(variance(y,i,0,y.length,mean(y,i,0,y.length)));
            numerator+=t[i]*sd;
            denominator+=sd;
            core[i]=numerator;
            weight[i]=denominator;
        }
        double[] sorted=omega.clone();
        Arrays.sort(sorted);
        double cap=percentile(sorted,.75);
        double scale=Math.sqrt(1.0/cases+1.0/controls);
        for (int i=0;i<n;i++) {
            double v=Math.min(cap,omega[i]);
            t[i]/=(v==0 ? 1 : v)*scale;
        }
        t[0]=t[n-1]=0;
        System.arraycopy(t,0,sorted,0,n);
        Arrays.sort(sorted);
        double low=percentile(sorted,.025),high=percentile(sorted,.975);
        var calls=new ArrayList<Call>();
        for (boolean upper:new boolean[]{true,false}) {
            for (Run r:runs(t,upper ? high : low,upper,chrom)) {
                if (r.significant<opts.sites || r.end-r.start<opts.sites) continue;
                // The reference includes the CpG after the displayed interval in both prefix sums.
                double delta=(core[r.end]-core[r.start-1])/(weight[r.end]-weight[r.start-1]);
                if (!Double.isFinite(delta) || Math.abs(delta)<opts.difference) continue;
                calls.add(new Call(r,delta,range(y,mask,r,0,cases),range(y,mask,r,cases,y.length)));
            }
        }
        return new Result(cap,low,high,masked,calls);
    }

    static boolean selected(Call call,Options opt) {
        return call.caseRange<=opt.caseRange && call.controlRange<=opt.controlRange;
    }

    private static void execute(Map<String,String> args,Path dir,Map<String,Object> manifest,List<String> warnings)
            throws IOException {
        Pin index=input(args,"index"),table=input(args,"samples");
        var all=samples(table.path(),index);
        int cases=(int)all.stream().filter(Sample::isCase).count();
        Options opt=new Options(FollowupSupport.integer(args,"min-cov",5,1,Integer.MAX_VALUE),
                FollowupSupport.integer(args,"min-cpg",5,1,Integer.MAX_VALUE),
                limit(args,"min-diff","0.2"),limit(args,"max-case-range","1"),limit(args,"max-control-range","1"));
        manifest.put("camel_revision",REVISION);
        manifest.put("index_sha256",index.sha256());
        manifest.put("samples_sha256",table.sha256());
        manifest.put("counts",all.stream().map(s->Map.of("sample",s.id,"sha256",s.file.sha256(),
                "group",s.isCase?"case":"control")).toList());
        manifest.put("min_cov",opt.coverage);
        manifest.put("min_cpg",opt.sites);
        manifest.put("min_diff",opt.difference);
        manifest.put("case_range_limit",opt.caseRange);
        manifest.put("control_range_limit",opt.controlRange);
        int count=0,retained=0;
        long masked=0;
        try (var raw=VariantScoreAnalysis.output(dir,"dmrs.tsv",COLUMNS);
             var filtered=VariantScoreAnalysis.output(dir,"selected.tsv",COLUMNS);
             var review=VariantScoreAnalysis.output(dir,"review.tsv","chrom","start","stop","n",
                     "significant_sites","case_range","control_range","selected");
             var stats=VariantScoreAnalysis.output(dir,"chromosomes.tsv","chrom","sites","masked",
                     "omega_cap","t_lower","t_upper","calls")) {
            for (int c=1;c<=23;c++) {
                String chrom=c==23?"X":Integer.toString(c);
                int[] pos=positions(index,chrom);
                boolean[] mask=new boolean[pos.length];
                double[][] y=new double[all.size()][];
                for (int j=0;j<all.size();j++) y[j]=values(all.get(j),chrom,mask,opt.coverage);
                Result result=analyze(y,cases,mask,opt,chrom);
                stats.printRecord(chrom,pos.length,result.masked,result.cap,result.lower,result.upper,result.calls.size());
                masked+=result.masked;
                for (Call call:result.calls) {
                    Run r=call.span;
                    int start=pos[r.start],n=r.end-r.start;
                    long stop=(long)pos[r.end-1]+1;
                    boolean pass=selected(call,opt);
                    raw.printRecord(chrom,start,stop,n,call.difference);
                    review.printRecord(chrom,start,stop,n,r.significant,call.caseRange,call.controlRange,pass);
                    count++;
                    if (pass) {
                        filtered.printRecord(chrom,start,stop,n,call.difference);
                        retained++;
                    }
                }
            }
        }
        index.check();
        table.check();
        for (Sample s:all) s.file.check();
        manifest.put("regions",count);
        manifest.put("selected",retained);
        manifest.put("masked_sites",masked);
        warnings.add("Confirm every file uses the same index and sample order. The signed difference is control minus case. "
                +"The original weighted difference includes one more CpG than the displayed span.");
        if (masked>0) warnings.add(masked+" CpGs failed coverage in at least one sample. Their zeroed fractions remain in the chromosome statistics.");
        if (opt.caseRange<1 || opt.controlRange<1)
            warnings.add("selected.tsv applies an additional sample-mean range check. For original camel calls use dmrs.tsv.");
        if (retained==0) warnings.add("No retained regions. Review the thresholds and chromosome diagnostics before interpretation.");
    }
}
