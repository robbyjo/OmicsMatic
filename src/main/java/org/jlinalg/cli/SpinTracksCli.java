/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.BigWigMergeInput;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** P003. Compare supplied P-value signal tracks across a supplied SPIN partition. */
final class SpinTracksCli {
    private SpinTracksCli() {}

    private static final String HELP="""
            spin-tracks enrich --input states.bed[.gz] --sizes genome.sizes --assembly hg38
              --tracks tracks.tsv --out NEW [--missing covered|zero|error]
              BED4+ and bedGraph use nonoverlapping, zero-based half-open intervals sorted per
              chromosome. Supply chromosome lengths for the entire analysis genome. Manifest
              columns are mark, source, path (tab-separated). Use .bw/.bigWig or bedGraph[.gz].
              Computes log2(state mean / genome mean) from existing signals, without imputation.
              Missing inputs SKIP3. Invalid data FAIL2. See docs/literature/spin-tracks.md.
            """;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("enrich")) throw new IllegalArgumentException("Choose enrich");
            var opt=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("input","sizes","assembly","tracks","missing","out"));
            return VariantScoreAnalysis.execute("spin-tracks","enrich",opt,out,err,
                    (dir,m,w)->execute(opt,dir,m,w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See spin-tracks --help.");
            return 2;
        }
    }

    private static final class Signal {
        long covered;
        double sum, correction;
        void add(long bases,double value) {
            covered=Math.addExact(covered,bases);
            double increment=value*bases-correction;
            double next=sum+increment;
            if (!Double.isFinite(next)) throw new IllegalArgumentException("Signal integral overflow");
            correction=(next-sum)-increment;
            sum=next;
        }
        double mean(long bases,String missing) {
            long denominator=missing.equals("zero") ? bases : covered;
            return denominator>0 ? sum/denominator : Double.NaN;
        }
    }

    private static final class State {
        long bases;
        int intervals;
        Signal signal;
    }

    private record Region(long start,long end,State state) {}

    private static final class Chromosome {
        final long length;
        final List<Region> regions=new ArrayList<>();
        int cursor;
        long priorEnd;
        Chromosome(long length) { this.length=length; }

        void validate(long a,long b) {
            if (a<0 || b<=a || b>length || a<priorEnd)
                throw new IllegalArgumentException("Check sorted, disjoint, in-bounds intervals at "+a+"-"+b);
            priorEnd=b;
        }

        // Advance a single cursor per chromosome, retaining regions split across signal records.
        void accept(Signal whole,long a,long b,double value) {
            validate(a,b);
            if (!Double.isFinite(value)) throw new IllegalArgumentException("Nonfinite signal at "+a);
            whole.add(b-a,value);
            while (cursor<regions.size()) {
                var region=regions.get(cursor);
                if (region.start>=b) break;
                long overlap=Math.min(b,region.end)-Math.max(a,region.start);
                if (overlap>0) region.state.signal.add(overlap,value);
                if (region.end>b) break;
                cursor++;
            }
        }
    }

    private static final class Partition {
        final Map<String,Chromosome> chromosomes=new LinkedHashMap<>();
        final Map<String,State> states=new LinkedHashMap<>();
        long total, assigned;

        Chromosome chromosome(String name) {
            var c=chromosomes.get(name);
            if (c==null) throw new IllegalArgumentException("Chromosome absent from --sizes: "+name);
            return c;
        }

        Partition(Path sizes,Path bed) throws IOException {
            rows(sizes,2,true,fields-> {
                long length=Long.parseLong(fields[1]);
                if (length<=0 || chromosomes.putIfAbsent(fields[0],new Chromosome(length))!=null)
                    throw new IllegalArgumentException("Invalid or duplicate chromosome length");
                total=Math.addExact(total,length);
            });
            rows(bed,4,false,fields-> {
                var c=chromosome(fields[0]);
                long a=Long.parseLong(fields[1]), b=Long.parseLong(fields[2]);
                c.validate(a,b);
                if (fields[3].isBlank() || fields[3].equals("."))
                    throw new IllegalArgumentException("Missing state label");
                var state=states.computeIfAbsent(fields[3],k->new State());
                state.bases+=b-a;
                state.intervals++;
                assigned+=b-a;
                c.regions.add(new Region(a,b,state));
            });
        }

        Signal summarize(Path path) throws IOException {
            Signal whole=new Signal();
            chromosomes.values().forEach(c->{c.cursor=0; c.priorEnd=0;});
            states.values().forEach(s->s.signal=new Signal());
            String name=path.getFileName().toString().toLowerCase(Locale.ROOT);
            if (name.endsWith(".bw") || name.endsWith(".bigwig")) {
                try (var bw=new BigWigMergeInput(path)) {
                    for (var entry:bw.chromosomes().entrySet()) {
                        var c=chromosome(entry.getKey());
                        if (c.length!=entry.getValue())
                            throw new IOException("BigWig and --sizes disagree for "+entry.getKey());
                        int window=1<<20;
                        for (long start=0;start<c.length;start+=window) {
                            long offset=start;
                            bw.visit(entry.getKey(),start,Math.min(c.length,start+window),
                                    (a,b,v)->c.accept(whole,offset+a,offset+b,v));
                        }
                    }
                }
            } else {
                rows(path,4,true,f->chromosome(f[0]).accept(whole,Long.parseLong(f[1]),
                        Long.parseLong(f[2]),Double.parseDouble(f[3])));
            }
            if (whole.covered==0) throw new IOException("No signal intervals in "+path);
            return whole;
        }
    }

    private static void rows(Path file,int columns,boolean exact,java.util.function.Consumer<String[]> action)
            throws IOException {
        try (var reader=FollowupSupport.textReader(file)) {
            int n=0, records=0;
            for (String line;(line=reader.readLine())!=null;) {
                n++;
                if (line.isBlank() || line.startsWith("#") || line.startsWith("track ") || line.startsWith("browser ")) continue;
                String[] fields=line.split("\t",columns+1);
                try {
                    if (fields.length<columns || (exact && fields.length!=columns) || fields[0].isBlank())
                        throw new IllegalArgumentException("Expected "+columns+" tab-separated columns");
                    action.accept(fields);
                    records++;
                } catch (IllegalArgumentException ex) {
                    throw new IOException(file+" line "+n+": "+ex.getMessage(),ex);
                }
            }
            if (records==0) throw new IOException("No records in "+file);
        }
    }

    private static Object display(double x) {
        if (Double.isNaN(x)) return "NA";
        return x==Double.NEGATIVE_INFINITY ? "-Inf" : x;
    }

    private static void execute(Map<String,String> opt,Path dir,Map<String,Object> manifest,List<String> warnings)
            throws IOException {
        Pin states=input(opt,"input"), sizes=input(opt,"sizes");
        Partition partition=new Partition(sizes.path(),states.path());
        Pin tracks=input(opt,"tracks");
        String assembly=FollowupSupport.required(opt,"assembly");
        String missing=opt.getOrDefault("missing","covered");
        if (!Set.of("covered","zero","error").contains(missing))
            throw new IOException("Choose --missing covered, zero or error");
        if (partition.total!=partition.assigned)
            warnings.add((partition.total-partition.assigned)+" bases lack states. Genome means include these regions. Check the scope of --sizes.");
        manifest.put("assembly",assembly);
        manifest.put("missing",missing);
        manifest.put("states_sha256",states.sha256());
        manifest.put("sizes_sha256",sizes.sha256());
        manifest.put("tracks_sha256",tracks.sha256());
        var header=new ArrayList<>(List.of("mark","source"));
        for (String name:partition.states.keySet()) {
            if (name.equals("mark") || name.equals("source")) throw new IOException("Reserved state label "+name);
            header.add(name);
        }
        var pins=new ArrayList<>(List.of(states,sizes,tracks));
        var marks=new HashSet<String>();
        try (var table=open(tracks.path(),"mark","source","path");
             var result=output(dir,"enrichment.tsv","mark","source","state","intervals","state_bp","covered_bp",
                     "signal_sum","state_mean","genome_mean","log2_enrichment");
             var genome=output(dir,"genome.tsv","mark","source","assembly","missing","genome_bp",
                     "assigned_bp","covered_bp","signal_sum","genome_mean","sha256");
             var matrix=output(dir,"heatmap.tsv",header.toArray(String[]::new))) {
            for (var row:table) {
                String mark=field(row,"mark"), source=field(row,"source");
                if (!marks.add(mark)) throw new IOException("Duplicate mark "+mark);
                Pin file=Pin.read(tracks.path().resolveSibling(field(row,"path")).normalize());
                pins.add(file);
                Signal whole=partition.summarize(file.path());
                if (whole.covered<partition.total) {
                    long gap=partition.total-whole.covered;
                    if (missing.equals("error")) throw new IOException(mark+" lacks signal over "+gap+" bases");
                    warnings.add(mark+" has "+gap+" uncovered bases. Verify --sizes and --missing "+missing+".");
                }
                double mean=whole.mean(partition.total,missing);
                genome.printRecord(mark,source,assembly,missing,partition.total,partition.assigned,whole.covered,
                        whole.sum,mean,file.sha256());
                var values=new ArrayList<Object>(List.of(mark,source));
                int undefined=0, zeros=0;
                for (var entry:partition.states.entrySet()) {
                    State state=entry.getValue();
                    Signal signal=state.signal;
                    double local=signal.mean(state.bases,missing);
                    double log=mean>0 && local>=0 ? (Math.log(local)-Math.log(mean))/Math.log(2) : Double.NaN;
                    if (Double.isNaN(log)) undefined++;
                    if (log==Double.NEGATIVE_INFINITY) zeros++;
                    values.add(display(log));
                    result.printRecord(mark,source,entry.getKey(),state.intervals,state.bases,signal.covered,
                            signal.sum,display(local),mean,display(log));
                }
                matrix.printRecord(values.toArray());
                if (undefined>0) warnings.add(mark+": "+undefined+" undefined enrichments (NA). Check coverage and mean signal signs.");
                if (zeros>0) warnings.add(mark+": "+zeros+" zero state means give -Inf. Check coverage before plotting.");
            }
        }
        if (marks.isEmpty()) throw new IOException("Supply at least one track");
        for (var pin:pins) pin.check();
    }
}
