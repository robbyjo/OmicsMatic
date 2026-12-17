/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Numerical position summaries and window averages on supplied P013 observations. */
final class SeqPatternCli {
    private SeqPatternCli() {}
    private static final String HELP = """
            seqpattern average --input counts.tsv --series series.tsv --population N --length L --out NEW
            seqpattern events --input events.tsv --series series.tsv --records ids.tsv --length L --out NEW
              Optional --up U (default half of L rounded to even on ties) and --window W (default 1).
              series.tsv contains series and span. Counts use series, position and count.
              Events use series, position and id. Supply the full population in ids.tsv (column id).
              Positions are one-based. All records must share the same length. Omitted positions are zero.
              Use 1 to 12 numerical series. P013 used non-overlapping windows of 3 and 10.
              Produces positions.tsv, profile.tsv and profile.svg. Events also writes totals by record.
              Numerical summaries only. No raw sequence input or scanning.
              SKIP3 missing file. FAIL2 invalid data or options. Check WARNINGS.md before retrying.
              See docs/literature/seqpattern.md for examples and limits.
            """;
    private static final int MAX_POSITIONS = 2_000_000;
    private static final int MAX_RECORD_CELLS = 5_000_000;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            boolean events = op.equals("events");
            if (!events && !op.equals("average")) throw new IllegalArgumentException("Choose average or events");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("input","out","series","length","window","up",events ? "records" : "population"));
            return VariantScoreAnalysis.execute("seqpattern",op,opts,out,err,
                    (dir,m,w) -> analyze(events,opts,dir,m,w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See seqpattern --help.");
            return 2;
        }
    }

    private record Channel(String name, int index, long[] counts, BitSet seen) {}
    private record Layout(int length, int up, int window, int population) {}

    private static String label(CSVRecord row, String name) throws IOException {
        String s = field(row,name);
        if (s.codePoints().anyMatch(c -> Character.isISOControl(c) || c == 0xfffe || c == 0xffff
                || c == 0xfffd || (c >= 0xd800 && c <= 0xdfff))) {
            throw new IOException("Check the " + name + " label at row " + row.getRecordNumber());
        }
        return s;
    }

    private static Map<String,Channel> channels(Path file, int length) throws IOException {
        Map<String,Channel> result = new LinkedHashMap<>();
        long cells = 0;
        try (var t = open(file,"series","span")) {
            for (var row : t) {
                String name = label(row,"series");
                if (result.containsKey(name)) throw new IOException("Use unique series names");
                if (result.size() >= 12) throw new IOException("Supply at most 12 series per plot");
                int span = positive(field(row,"span"),"span");
                if (span > length) throw new IOException("Span exceeds the common length for " + name);
                int n = length-span+1;
                cells += n;
                if (cells > MAX_POSITIONS) throw new IOException("Reduce the total position count to " + MAX_POSITIONS);
                result.put(name,new Channel(name,result.size(),new long[n],new BitSet(n)));
            }
        }
        if (result.isEmpty()) throw new IOException("Define at least one series");
        return result;
    }

    private static Map<String,long[]> records(Path file, int n) throws IOException {
        Map<String,long[]> records = new LinkedHashMap<>();
        try (var t = open(file,"id")) {
            for (var row : t) {
                if (records.size() >= MAX_RECORD_CELLS/n) {
                    throw new IOException("Reduce the number of record and series combinations to " + MAX_RECORD_CELLS);
                }
                if (records.putIfAbsent(label(row,"id"),new long[n]) != null) {
                    throw new IOException("List each record ID once");
                }
            }
        }
        if (records.isEmpty()) throw new IOException("List the full population including records without events");
        return records;
    }

    private static long count(CSVRecord r) throws IOException {
        String s = field(r,"count");
        try {
            long n = Long.parseLong(s);
            if (n >= 0) return n;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Supply a nonnegative integer count at row " + r.getRecordNumber());
    }

    private static void collect(Path file, Map<String,Channel> series, Map<String,long[]> records,
                                List<String> warnings) throws IOException {
        int repeated = 0;
        try (var t = open(file,"series","position",records == null ? "count" : "id")) {
            for (var row : t) {
                Channel channel = series.get(label(row,"series"));
                if (channel == null) throw new IOException("Undeclared series at row " + row.getRecordNumber());
                int i = positive(field(row,"position"),"position")-1;
                if (i >= channel.counts.length) {
                    throw new IOException("Position beyond length - span + 1 for " + channel.name
                            + " at row " + row.getRecordNumber() + ". Check the input coordinates");
                }
                long value = 1;
                if (records == null) {
                    value = count(row);
                    if (channel.seen.get(i)) repeated++;
                    channel.seen.set(i);
                } else {
                    long[] cells = records.get(label(row,"id"));
                    if (cells == null) throw new IOException("Unlisted record ID at row " + row.getRecordNumber());
                    cells[channel.index] = Math.incrementExact(cells[channel.index]);
                }
                channel.counts[i] = Math.addExact(channel.counts[i],value);
            }
        }
        if (repeated > 0) warnings.add("WARNING. Summed " + repeated
                + " additional count rows at repeated series positions. Check for accidental duplicates.");
    }

    private static void totals(Path dir, Collection<Channel> series,
                               Map<String,long[]> records) throws IOException {
        try (var detail = output(dir,"record-series.tsv","id","series","count");
             var sums = output(dir,"records.tsv","id","total")) {
            for (var entry : records.entrySet()) {
                long n = 0;
                for (Channel c : series) {
                    long v = entry.getValue()[c.index];
                    n = Math.addExact(n,v);
                    detail.printRecord(entry.getKey(),c.name,v);
                }
                sums.printRecord(entry.getKey(),n);
            }
        }
    }

    private static void summarize(Path dir, Collection<Channel> series, Layout layout) throws IOException {
        List<SeqPatternPlot.Series> curves = new ArrayList<>();
        try (var positions = output(dir,"positions.tsv","series","position","count","frequency");
             var profile = output(dir,"profile.tsv","series","start","end","midpoint","count","frequency")) {
            for (Channel channel : series) {
                long[] counts = channel.counts;
                int n = 1+(counts.length-1)/layout.window;
                double[] x = new double[n], y = new double[n];
                int start = 0;
                for (int i = 0; i < n; i++) {
                    int end = start+Math.min(counts.length-start,layout.window);
                    long sum = 0;
                    for (int j = start; j < end; j++) {
                        sum = Math.addExact(sum,counts[j]);
                        positions.printRecord(channel.name,j+1,counts[j],(double)counts[j]/layout.population);
                    }
                    // The reference averages a clipped block of frequencies at its actual midpoint.
                    x[i] = ((start+1.0)+end)/2-layout.up-1;
                    y[i] = (double)sum/layout.population/(end-start);
                    profile.printRecord(channel.name,start+1,end,x[i],sum,y[i]);
                    start = end;
                }
                curves.add(new SeqPatternPlot.Series(channel.name,x,y));
            }
        }
        SeqPatternPlot.write(dir.resolve("profile.svg"),curves,layout.up,layout.length-layout.up);
    }

    private static void analyze(boolean events, Map<String,String> opts, Path dir, Map<String,Object> m,
                                List<String> warnings) throws IOException {
        int length = positive(FollowupSupport.required(opts,"length"),"length");
        int window = positive(opts.getOrDefault("window","1"),"window");
        int up = FollowupSupport.integer(opts,"up",(int)Math.rint(length/2.0),0,length);
        var source = input(opts,"input");
        var definitions = input(opts,"series");
        var channels = channels(definitions.path(),length);
        Pin ids = events ? input(opts,"records") : null;
        Map<String,long[]> records = events ? records(ids.path(),channels.size()) : null;
        int population = events ? records.size() : positive(FollowupSupport.required(opts,"population"),"population");
        try {
            collect(source.path(),channels,records,warnings);
            if (events) totals(dir,channels.values(),records);
            summarize(dir,channels.values(),new Layout(length,up,window,population));
        } catch (ArithmeticException ex) {
            throw new IOException("A count exceeds signed 64-bit capacity. Check counts and duplicate rows",ex);
        }
        m.put("input_sha256",source.sha256());
        m.put("series_sha256",definitions.sha256());
        m.put("study","P013");
        m.put("plot_reference","seqPattern 1.16.0");
        m.put("length",length);
        m.put("flank_up",up);
        m.put("flank_down",length-up);
        m.put("window",window);
        m.put("population",population);
        m.put("series_count",channels.size());
        if (ids != null) {
            m.put("records_sha256",ids.sha256());
            ids.check();
        }
        source.check();
        definitions.check();
    }
}
