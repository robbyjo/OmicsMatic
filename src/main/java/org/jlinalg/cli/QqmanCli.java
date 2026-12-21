/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Default qqman coordinates with a separate reader for the R049 deposit. */
final class QqmanCli {
    private QqmanCli() {}

    private static final String HELP = """
            qqman plot --input FILE --out NEW [--format plink|r049] [--coordinates true|false]
                        [--title TEXT] [--labels FILE]
            qqman manhattan uses the same options. qqman qq requires only the probability column.
            Use a tab-separated table with CHR, BP, SNP, P. Supply positive integer chromosomes
            and positions, and 0 < P <= 1. QQ keeps finite 0 < P < 1 only.
            For Yan et al. use --format r049. X maps to 23, the suggestive threshold changes
            to 1e-6, and plotting IDs use CHR:BP:effect:other allele.
            Labels use tab-separated CHR, BP, LABEL with one unambiguous site per label.
            Use --coordinates true for full TSV exports. See docs/literature/qqman.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            if (!Set.of("plot","manhattan","qq").contains(op))
                throw new IllegalArgumentException("Choose plot, manhattan or qq");
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("input","format","coordinates","labels","title","out"));
            return execute("qqman",op,options,out,err,(dir,m,w) -> analyze(op,options,dir,m,w));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See qqman --help.");
            return 2;
        }
    }

    private static long site(int chr, int bp) { return ((long)chr<<32) | bp; }
    private static int chromosome(long key) { return (int)(key>>>32); }
    private static int bp(long key) { return (int)key; }
    private static double score(double p) { return p==1 ? 0 : -Math.log10(p); }
    private static double expected(int i,int n) {
        double a = n<=10 ? 0.375 : 0.5;
        return score((i+1.0-a)/(n+1.0-2*a));
    }

    private static double value(String raw, long row) throws IOException {
        return switch (raw) {
            case "NA","NaN","Inf","+Inf","-Inf" -> Double.NaN;
            default -> {
                try { yield Double.parseDouble(raw); }
                catch (NumberFormatException e) { throw new IOException("Check numeric P at data row "+row); }
            }
        };
    }

    // Retain identifiers only for the optional full export. A stable permutation
    // preserves input order for variants sharing a position, including indels.
    private static final class Data {
        long[] keys;
        double[] probabilities = new double[4096];
        String[] names;
        int size, retained, suggestive, significant;
        double max;
        Data(boolean manhattan, boolean export) {
            if (manhattan) keys = new long[4096];
            if (manhattan && export) names = new String[4096];
        }
        void add(long key, double p, String id, double threshold) throws IOException {
            if (size==probabilities.length) {
                long capacity = 2L*size;
                if (capacity>Integer.MAX_VALUE-8 || capacity*(names!=null ? 132 : keys!=null ? 36 : 18)
                        > Runtime.getRuntime().maxMemory()*.8)
                    throw new IOException("Increase Java -Xmx or disable --coordinates for this input size");
                probabilities = Arrays.copyOf(probabilities,(int)capacity);
                if (keys!=null) keys = Arrays.copyOf(keys,(int)capacity);
                if (names!=null) names = Arrays.copyOf(names,(int)capacity);
            }
            probabilities[size] = p;
            if (keys!=null) keys[size] = key;
            if (names!=null) names[size] = id;
            if (p<1) retained++;
            if (p<threshold) suggestive++;
            if (p<5e-8) significant++;
            max = Math.max(max,score(p));
            size++;
        }
        int[] order() {
            int[] a = new int[size];
            boolean sorted = true;
            for (int i=0;i<size;i++) {
                a[i]=i;
                if (i>0 && keys[i]<keys[i-1]) sorted=false;
            }
            if (!sorted) mergeSort(a,new int[size],0,size);
            return a;
        }
        private void mergeSort(int[] a,int[] tmp,int lo,int hi) {
            if (hi-lo<2) return;
            int mid = (hi+lo)>>>1;
            mergeSort(a,tmp,lo,mid);
            mergeSort(a,tmp,mid,hi);
            if (keys[a[mid-1]]<=keys[a[mid]]) return;
            int left=lo, right=mid;
            for (int i=lo;i<hi;i++)
                tmp[i] = right==hi || left<mid && keys[a[left]]<=keys[a[right]] ? a[left++] : a[right++];
            System.arraycopy(tmp,lo,a,lo,hi-lo);
        }
    }

    private static Data read(Pin file,boolean study,boolean manhattan,boolean export,
                             double threshold,List<String> warnings) throws IOException {
        String chr=study?"chromosome":"CHR", pos=study?"position":"BP", probability=study?"p_value":"P";
        String[] columns = !manhattan ? new String[]{probability}
                : study ? new String[]{chr,pos,probability,"effect_allele","non-effect_allele"}
                : new String[]{chr,pos,probability,"SNP"};
        var data = new Data(manhattan,export);
        long excluded=0;
        try (var input=open(file.path(),columns)) {
            for (var row:input) {
                double p=value(field(row,probability),row.getRecordNumber());
                if (!manhattan && !(p>0 && p<1)) { excluded++; continue; }
                if (!(p>0 && p<=1))
                    throw new IOException("Manhattan needs 0 < P <= 1 at data row "+row.getRecordNumber()
                            +". Check rounding or missing values. Use qq for filtered ranks only");
                long key=0;
                String id=null;
                if (manhattan) {
                    String c=field(row,chr);
                    int ch=study && c.equals("X") ? 23 : positive(c,chr);
                    int b=positive(field(row,pos),pos);
                    if (study && ch>23) throw new IOException("Check the R049 chromosome at data row "+row.getRecordNumber());
                    key=site(ch,b);
                    if (study) {
                        String ea=field(row,"effect_allele"), other=field(row,"non-effect_allele");
                        if (export) id=ch+":"+b+":"+ea+":"+other;
                    } else id=field(row,"SNP");
                }
                data.add(key,p,id,threshold);
            }
        }
        file.check();
        if (excluded>0) warnings.add("QQ omitted "+excluded+" rows outside finite 0 < P < 1. Review the input counts.");
        return data;
    }

    private static String caption(String s,String key,int limit) throws IOException {
        if (s.isBlank() || s.length()>limit || s.chars().anyMatch(Character::isISOControl))
            throw new IOException("Use 1 to "+limit+" printable characters for "+key);
        return s;
    }

    private static Map<Long,String> labels(Map<String,String> opts,Map<String,Object> manifest) throws IOException {
        var sites = new HashMap<Long,String>();
        if (!opts.containsKey("labels")) return sites;
        Pin pin = input(opts,"labels");
        manifest.put("labels_sha256",pin.sha256());
        try (var t = open(pin.path(),"CHR","BP","LABEL")) {
            for (var row:t) {
                long k=site(positive(field(row,"CHR"),"CHR"),positive(field(row,"BP"),"BP"));
                if (sites.put(k,caption(field(row,"LABEL"),"LABEL",42))!=null)
                    throw new IOException("Use one label per chromosome and position");
            }
        }
        pin.check();
        if (sites.isEmpty() || sites.size()>12) throw new IOException("Use 1 to 12 lead labels per plot");
        return sites;
    }

    private record Group(int chr,int start,int end,long offset,double tick) {}

    private static List<Group> groups(long[] keys,int[] order) throws IOException {
        var result = new ArrayList<Group>();
        long last=0;
        for (int start=0,end;start<order.length;start=end) {
            int chr=chromosome(keys[order[start]]);
            end=start+1;
            while (end<order.length && chromosome(keys[order[end]])==chr) end++;
            long offset=start==0 ? 0 : last+1-bp(keys[order[start]]);
            last=offset+bp(keys[order[end-1]]);
            if (last>(1L<<52)) throw new IOException("Cumulative position exceeds precise half-base tick range");
            double tick=offset+0.5*((long)bp(keys[order[(start+end-1)>>>1]])+bp(keys[order[(start+end)>>>1]]));
            result.add(new Group(chr,start,end,offset,tick));
        }
        return result;
    }

    private static void manhattan(Data d,Path dir,Map<Long,String> labels,TableWriter stats,
                                  String title,boolean study,double threshold) throws IOException {
        int[] order=d.order();
        List<Group> groups=groups(d.keys,order);
        long last=groups.get(groups.size()-1).offset+bp(d.keys[order[d.size-1]]);
        double minX=Math.floor(-.03*last), maxX=Math.ceil(1.03*last), maxY=Math.ceil(d.max);
        stats.printRecord("manhattan_points",d.size);
        stats.printRecord("manhattan_xmin",minX);
        stats.printRecord("manhattan_xmax",maxX);
        stats.printRecord("manhattan_ymin",0);
        stats.printRecord("manhattan_ymax",maxY);
        stats.printRecord("suggestiveline",score(threshold));
        stats.printRecord("genomewideline",score(5e-8));
        stats.printRecord("p_below_suggestive",d.suggestive);
        stats.printRecord("p_below_genome_wide",d.significant);
        boolean single=groups.size()==1;
        String axis=single ? "Chromosome "+groups.get(0).chr+" position (bp)" : "Chromosome";
        try (var graph=new QqmanPlot(title,d.size,false,minX,maxX,maxY,axis);
             var ticks=output(dir,"ticks.tsv","CHR","POSITION","COUNT");
             var rows=d.names==null?null:output(dir,"manhattan.tsv","CHR","BP","SNP","P","POSITION","LOGP")) {
            int index=0;
            for (Group g:groups) {
                ticks.printRecord(g.chr,g.tick,g.end-g.start);
                if (!single) graph.chromosomeTick(g.tick,study && g.chr==23?"X":Integer.toString(g.chr));
                graph.series(index++);
                for (int i=g.start;i<g.end;i++) {
                    int at=order[i];
                    long key=d.keys[at],x=g.offset+bp(key);
                    double p=d.probabilities[at],y=score(p);
                    graph.point(x,y);
                    if (rows!=null) rows.printRecord(g.chr,bp(key),d.names[at],p,x,y);
                    if (!labels.isEmpty()) {
                        String label=labels.remove(key);
                        if (label!=null) {
                            if (i+1<g.end && d.keys[order[i+1]]==key)
                                throw new IOException("Ambiguous label at "+g.chr+":"+bp(key)+". Resolve tied positions");
                            graph.label(x,y,label);
                        }
                    }
                }
            }
            if (!labels.isEmpty()) throw new IOException("Missing label position for "+labels.values().iterator().next());
            graph.manhattan(dir.resolve("manhattan.png"),single,score(threshold));
        }
    }

    private static void qq(Data d,Path dir,TableWriter stats,String title,boolean export) throws IOException {
        // P=1 stays in Manhattan and sorts after all usable QQ probabilities.
        Arrays.sort(d.probabilities,0,d.size);
        int n=d.retained;
        double maxX=expected(0,n);
        stats.printRecord("qq_points",n);
        stats.printRecord("qq_xmin",0);
        stats.printRecord("qq_xmax",maxX);
        stats.printRecord("qq_ymin",0);
        stats.printRecord("qq_ymax",d.max);
        try (var graph=new QqmanPlot(title,n,true,0,maxX,d.max,"Expected −log₁₀(p)");
             var rows=export?output(dir,"qq.tsv","RANK","P","EXPECTED","OBSERVED"):null) {
            graph.series(0);
            for (int i=0;i<n;i++) {
                double p=d.probabilities[i], x=expected(i,n), y=score(p);
                graph.point(x,y);
                if (rows!=null) rows.printRecord(i+1,p,x,y);
            }
            graph.qq(dir.resolve("qq.png"));
        }
    }

    private static void analyze(String op,Map<String,String> opts,Path dir,Map<String,Object> m,
                                List<String> warnings) throws IOException {
        boolean study=switch (opts.getOrDefault("format","plink")) {
            case "plink" -> false;
            case "r049" -> true;
            default -> throw new IOException("Select --format plink or r049");
        };
        boolean export=switch (opts.getOrDefault("coordinates","false")) {
            case "true" -> true;
            case "false" -> false;
            default -> throw new IOException("Set --coordinates true or false");
        };
        String title=caption(opts.getOrDefault("title","Genome-wide association"),"title",80);
        boolean manhattan=!op.equals("qq"), qq=!op.equals("manhattan");
        if (!manhattan && opts.containsKey("labels")) throw new IOException("Use labels with plot or manhattan");
        var file=input(opts,"input");
        var lead=labels(opts,m);
        m.put("input_sha256",file.sha256());
        m.put("format",study?"r049":"plink");
        m.put("coordinates_exported",export);
        double threshold=study?1e-6:1e-5;
        Data data=read(file,study,manhattan,export,threshold,warnings);
        if (data.size==0 || qq && data.retained==0)
            throw new Unavailable("No usable points. For QQ supply finite probabilities strictly between zero and one");
        if (qq && data.size>data.retained)
            warnings.add("QQ omitted "+(data.size-data.retained)+" rows with P=1. Manhattan retains them.");
        if (study && manhattan)
            warnings.add("R049 maps X to 23 and uses allele-based plotting IDs. Verify any rsIDs in the label file. "
                    +"The blue line uses 1e-6 and the red line 5e-8. Apply any study-wide correction separately.");
        try (var stats=output(dir,"summary.tsv","key","value")) {
            if (manhattan) manhattan(data,dir,lead,stats,title,study,threshold);
            if (qq) qq(data,dir,stats,title,export);
        }
    }
}
