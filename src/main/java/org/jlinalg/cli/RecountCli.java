/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Numeric recount operations on prepared human gene-level assays and the R015 coTWAS expression filter. */
final class RecountCli {
    private RecountCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                    recount quantify --counts TSV --genes TSV [--samples TSV] --out NEW
                      --mode processed|reads|auc|mapped --denominator sum|numMapped
                      Optional for converted counts: --round true|false
                      For scaling: --target-size 40000000 and, in mapped mode, --read-length 100
                    recount cotwas --counts TSV --genes TSV --samples TSV --out NEW
                      One already-selected cohort and region, processed counts and numMapped.
                    Count table starts with gene followed by samples. Match gene and Length in genes.tsv.
                    cotwas additionally requires Symbol and gencodeID. See docs/literature/recount.md.
                    SKIP3 unavailable input. FAIL2 invalid input or undefined filters. Read WARNINGS.md.""");
            return 0;
        }
        try {
            boolean study=args[0].equals("cotwas");
            if (!study && !args[0].equals("quantify")) throw new IllegalArgumentException("Choose quantify or cotwas");
            var allowed=study ? Set.of("counts","genes","samples","out") :
                    Set.of("counts","genes","samples","out","mode","denominator","round","target-size","read-length");
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("recount",args[0],opts,out,err,
                    (dir,m,w)->analyze(opts,study,dir,m,w));
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See recount --help.");
            return 2;
        }
    }

    private record Gene(String id, double length, String gencode, String symbol) {}
    private record Column(double mapped, double factor) {}

    private static double aboveZero(String value, String key) throws IOException {
        double n=number(value,key);
        if (n<=0) throw new IOException("Require positive "+key);
        return n;
    }

    private static boolean flag(String value, String key) throws IOException {
        return switch (value.toLowerCase(Locale.ROOT)) {
            case "true" -> true;
            case "false" -> false;
            default -> throw new IOException("Use true or false for "+key);
        };
    }

    private static double value(CSVRecord row,String key) throws IOException {
        return aboveZero(field(row,key),key);
    }

    private record Settings(String mode, boolean mapped, boolean round, double target, double length) {
        static Settings parse(Map<String,String> o, boolean study) throws IOException {
            String mode=o.getOrDefault("mode","processed"), den=o.getOrDefault("denominator",study?"numMapped":"sum");
            if (!Set.of("processed","reads","auc","mapped").contains(mode)) throw new IOException("Unknown count mode");
            if (!Set.of("sum","numMapped").contains(den)) throw new IOException("Use sum or numMapped as denominator");
            boolean scaling=mode.equals("auc") || mode.equals("mapped");
            if (!scaling && o.containsKey("target-size") || !mode.equals("mapped") && o.containsKey("read-length")
                    || mode.equals("processed") && o.containsKey("round"))
                throw new IOException("Check the mode-specific conversion options");
            return new Settings(mode,den.equals("numMapped"),flag(o.getOrDefault("round",String.valueOf(scaling)),"round"),
                    aboveZero(o.getOrDefault("target-size","40000000"),"target-size"),
                    aboveZero(o.getOrDefault("read-length","100"),"read-length"));
        }

        Column column(CSVRecord row) throws IOException {
            double factor=switch (mode) {
                case "processed" -> 1;
                case "reads" -> value(row,"auc") / (value(row,"mapped_read_count") / pairing(row));
                case "auc" -> target / value(row,"auc");
                case "mapped" -> target * length * Math.pow(pairing(row),2) /
                        (value(row,"mapped_read_count") * Math.pow(value(row,"avg_read_length"),2));
                default -> throw new AssertionError(mode);
            };
            if (!Double.isFinite(factor) || factor<=0) throw new IOException("Invalid count conversion factor");
            return new Column(mapped ? value(row,"numMapped") : 0, factor);
        }

        private static int pairing(CSVRecord row) throws IOException {
            return flag(field(row,"paired_end"),"paired_end") ? 2 : 1;
        }

        double convert(double n, Column c) throws IOException {
            double count=mode.equals("reads") ? n / c.factor : n * c.factor;
            if (!Double.isFinite(count) || n<0) throw new IOException("Require finite, nonnegative count values");
            return round ? Math.rint(count) : count;
        }
    }

    private static Map<String,Gene> genes(Pin p,boolean study) throws IOException {
        var meta=new HashMap<String,Gene>();
        try (var t=open(p.path(),"gene","Length")) {
            for (var row:t) {
                String id=field(row,"gene");
                var gene=new Gene(id,value(row,"Length"),study?field(row,"gencodeID"):"",study?field(row,"Symbol"):"");
                if (meta.put(id,gene)!=null) throw new IOException("Duplicate gene metadata for "+id);
            }
        }
        p.check();
        return meta;
    }

    private static Column[] columns(Map<String,String> opts,Settings settings,List<String> names,Map<String,Object> m) throws IOException {
        Column[] cols=new Column[names.size()];
        if (!opts.containsKey("samples") && !settings.mapped && settings.mode.equals("processed")) {
            Arrays.fill(cols,new Column(0,1));
            return cols;
        }
        Pin p=input(opts,"samples");
        var meta=new HashMap<String,Column>();
        try (var t=open(p.path(),"sample")) {
            for (var row:t) {
                String sample=field(row,"sample");
                if (meta.put(sample,settings.column(row))!=null) throw new IOException("Duplicate sample metadata for "+sample);
            }
        }
        p.check();
        m.put("samples_sha256",p.sha256());
        for (int i=0;i<cols.length;i++) {
            cols[i]=meta.remove(names.get(i));
            if (cols[i]==null) throw new IOException("No sample metadata for "+names.get(i));
        }
        if (!meta.isEmpty()) throw new IOException("Unexpected samples in metadata");
        return cols;
    }

    private static void analyze(Map<String,String> opts,boolean study,Path dir,Map<String,Object> m,List<String> w) throws IOException {
        var settings=Settings.parse(opts,study);
        Pin counts=input(opts,"counts"), annotation=input(opts,"genes");
        var meta=genes(annotation,study);
        List<Gene> genes=new ArrayList<>();
        List<double[]> matrix=new ArrayList<>();
        List<String> names;
        double[] denominator;
        try (var t=open(counts.path(),"gene")) {
            var header=t.getHeaderNames();
            if (!header.get(0).equals("gene") || header.size()<2 || header.stream().anyMatch(String::isBlank))
                throw new IOException("Count header must begin with gene followed by unique sample IDs");
            names=header.subList(1,header.size());
            int n=names.size();
            var cols=columns(opts,settings,names,m);
            denominator=new double[n];
            for (var row:t) {
                String id=field(row,"gene");
                Gene gene=meta.remove(id);
                if (gene==null) throw new IOException("Duplicate count row or missing gene metadata for "+id);
                genes.add(gene);
                var x=new double[n];
                for (int i=0;i<n;i++) {
                    x[i]=settings.convert(number(row.get(i+1),"count for "+id),cols[i]);
                    denominator[i]+=x[i];
                }
                matrix.add(x);
            }
            if (genes.isEmpty() || !meta.isEmpty()) throw new IOException("Require matching, nonempty gene sets");
            for (int i=0;i<n;i++) {
                if (settings.mapped) denominator[i]=cols[i].mapped;
                if (!(denominator[i]>0 && Double.isFinite(denominator[i]))) throw new IOException("Invalid library size for "+names.get(i));
            }
        }
        counts.check();
        m.put("counts_sha256",counts.sha256());
        m.put("genes_sha256",annotation.sha256());
        m.put("mode",settings.mode);
        m.put("round",settings.round);
        if (settings.mode.equals("mapped")) m.put("read_length",settings.length);
        if (settings.mode.equals("mapped") || settings.mode.equals("auc")) m.put("target_size",settings.target);
        m.put("denominator",settings.mapped?"numMapped":"sum");
        m.put("recount_reference","1.36.0 (Bioconductor 3.22)");
        m.put("input_genes",genes.size());
        m.put("input_samples",names.size());
        double[][] rpkm=matrix.toArray(double[][]::new);
        int[] all=java.util.stream.IntStream.range(0,names.size()).toArray();
        if (!study) write(dir,"counts.tsv",names,genes,rpkm,all,null);
        for (int j=0;j<genes.size();j++) {
            double[] x=rpkm[j];
            for (int i=0;i<x.length;i++) {
                x[i]=x[i]/(genes.get(j).length/1000)/(denominator[i]/1e6);
                if (!Double.isFinite(x[i])) throw new IOException("Invalid RPKM. Check lengths and denominators");
            }
        }
        int[] keep=study?sampleFilter(dir,rpkm,names,w):all;
        boolean[] retain=geneFilter(dir,rpkm,genes,keep,study,w);
        m.put("retained_samples",keep.length);
        int ng=0;
        for (boolean flag:retain) if (flag) ng++;
        m.put("retained_genes",ng);
        write(dir,"rpkm.tsv",names,genes,rpkm,keep,retain);
        write(dir,"log2-rpkm.tsv",names,genes,rpkm,keep,retain);
        double[] sums=new double[names.size()];
        for (int g=0;g<genes.size();g++) if (retain[g]) for (int i:keep) sums[i]+=rpkm[g][i];
        for (int i:keep) {
            if (!Double.isFinite(sums[i])) throw new IOException("TPM denominator overflow");
            if (sums[i]==0) w.add("TPM is undefined for "+names.get(i)+". Review its zero retained RPKM total.");
        }
        for (int g=0;g<genes.size();g++) if (retain[g]) for (int i:keep) rpkm[g][i]=rpkm[g][i]/sums[i]*1e6;
        write(dir,"tpm.tsv",names,genes,rpkm,keep,retain);
        write(dir,"log2-tpm.tsv",names,genes,rpkm,keep,retain);
    }

    private static double logExpression(double x) {
        return Math.log(x+1)/Math.log(2);
    }

    private static void write(Path dir,String file,List<String> names,List<Gene> genes,double[][] x,
                              int[] columns,boolean[] retain) throws IOException {
        var header=new String[columns.length+1];
        header[0]="gene";
        for (int i=0;i<columns.length;i++) header[i+1]=names.get(columns[i]);
        boolean log=file.startsWith("log2-");
        try (var out=output(dir,file,header)) {
            var fields=new Object[header.length];
            for (int j=0;j<genes.size();j++) if (retain==null || retain[j]) {
                fields[0]=genes.get(j).id;
                for (int i=0;i<columns.length;i++) {
                    double value=x[j][columns[i]];
                    fields[i+1]=log?logExpression(value):value;
                }
                out.printRecord(fields);
            }
        }
    }

    private static void standardize(double[] values,String measure) throws IOException {
        double mean=Arrays.stream(values).average().orElse(Double.NaN);
        double sq=0;
        for (double v:values) sq+=(v-mean)*(v-mean);
        double sd=Math.sqrt(sq/(values.length-1));
        if (values.length<2 || !(sd>0 && Double.isFinite(sd)))
            throw new IOException("Undefined standard deviation for "+measure+". Check input variation or run quantify only");
        for (int i=0;i<values.length;i++) values[i]=(values[i]-mean)/sd;
    }

    private static int[] sampleFilter(Path dir,double[][] x,List<String> names,List<String> warnings) throws IOException {
        int n=names.size();
        if (n<3) throw new IOException("Require at least three preselected samples for coTWAS distances");
        double[][] log=new double[n][x.length];
        for (int g=0;g<x.length;g++) for (int i=0;i<n;i++) log[i][g]=logExpression(x[g][i]);
        double[] mean=new double[n];
        for (int i=1;i<n;i++) for (int j=0;j<i;j++) {
            double sum=0;
            double[] a=log[i],b=log[j];
            for (int g=0;g<a.length;g++) {
                double d=a[g]-b[g];
                sum+=d*d;
            }
            double dist=Math.sqrt(sum);
            mean[i]+=dist;
            mean[j]+=dist;
        }
        // dist(t(logRPKM)) becomes a square matrix with a zero diagonal before rowMeans2.
        for (int i=0;i<n;i++) mean[i]/=n;
        double[] z=mean.clone();
        standardize(z,"mean sample distance");
        int[] keep=new int[n];
        int size=0;
        try (var out=output(dir,"samples.tsv","sample","mean_distance","z","keep")) {
            for (int i=0;i<n;i++) {
                boolean pass=Math.abs(z[i])<=3;
                if (pass) keep[size++]=i;
                out.printRecord(names.get(i),mean[i],z[i],pass);
            }
        }
        if (size<n) warnings.add("Removed "+(n-size)+" sample outliers. Review samples.tsv before downstream analysis.");
        return Arrays.copyOf(keep,size);
    }

    private static boolean[] geneFilter(Path dir,double[][] x,List<Gene> genes,int[] keep,boolean study,
                                        List<String> warnings) throws IOException {
        int n=x.length;
        double[] median=new double[n],values=new double[keep.length],passing=new double[n];
        int[] zeros=new int[n];
        boolean[] expressed=new boolean[n],retain=new boolean[n];
        int size=0;
        for (int j=0;j<n;j++) {
            for (int i=0;i<keep.length;i++) {
                values[i]=x[j][keep[i]];
                if (values[i]==0) zeros[j]++;
            }
            Arrays.sort(values);
            int mid=values.length/2;
            median[j]=values.length%2==1?values[mid]:values[mid-1]/2+values[mid]/2;
            expressed[j]=5L*zeros[j]<=keep.length && median[j]>=0.1;
            if (expressed[j]) passing[size++]=median[j];
        }
        double[] z=new double[n];
        if (study) {
            double[] scores=Arrays.copyOf(passing,size);
            standardize(scores,"passing gene medians");
            Set<String> ids=new HashSet<>();
            int at=0;
            for (int g=0;g<n;g++) if (expressed[g]) {
                z[g]=scores[at++];
                if (Math.abs(z[g])>=3) continue;
                String[] idsInRow=genes.get(g).id.split("\\|",-1);
                if (idsInRow.length<2 || idsInRow[1].isBlank())
                    throw new IOException("Missing second pipe-delimited gene ID in "+genes.get(g).id);
                ids.add(idsInRow[1]);
            }
            int remapped=0,kept=0;
            for (int g=0;g<n;g++) {
                Gene gene=genes.get(g);
                boolean matched=ids.contains(gene.gencode);
                if (matched!=(expressed[g] && Math.abs(z[g])<3)) remapped++;
                retain[g]=matched && !gene.symbol.startsWith("MT-");
                if (retain[g]) kept++;
            }
            if (kept==0) throw new IOException("No retained genes. Check the second pipe field, gencodeID and MT- labels");
            if (remapped>0) warnings.add("GENCODE membership changed "+remapped+" row decisions. Check gene IDs and duplicate gencodeID values.");
        } else Arrays.fill(retain,true);
        try (var out=output(dir,"genes.tsv","gene","median_rpkm","zeros","expression_pass","median_z","keep")) {
            for (int g=0;g<n;g++) out.printRecord(genes.get(g).id,median[g],zeros[g],expressed[g],
                    study && expressed[g]?Double.toString(z[g]):"NA",retain[g]);
        }
        return retain;
    }
}
