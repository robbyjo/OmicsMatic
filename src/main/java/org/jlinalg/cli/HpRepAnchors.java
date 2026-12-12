/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import java.util.regex.Pattern;

/** Prepare HPRep anchor bins from the first three columns of a peaks BED. */
final class HpRepAnchors {
    static final String HELP = "anchors --peaks PEAKS.bed[.gz] --resolution BP --chromosomes N --out NEW_DIR";
    private static final Pattern SPACE = Pattern.compile("\\s+");
    // Every integer in [0, 2^53] is representable in the upstream R double format.
    private static final long MAX_EXACT = 1L << 53;
    private HpRepAnchors() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.stream(args).anyMatch(value -> Set.of("help","-h","--help").contains(value))) {
            out.println("hprep " + HELP);
            out.println("HPRep includes the bin containing the BED end, even on an exact bin boundary. "
                    + "Coordinates and the produced bin ends must be integers between zero and 2^53 inclusive. "
                    + "Its original helper requires a cross-bin peak on every autosome from chr1 to chrN.");
            return 0;
        }
        try {
            var options = FollowupSupport.options(args,Set.of("peaks","resolution","chromosomes","out"));
            return VariantScoreAnalysis.execute("HPRep","anchors",options,out,err,(products,manifest,warnings) -> {
                Path peaks = Path.of(FollowupSupport.required(options,"peaks"));
                long resolution = exact(FollowupSupport.required(options,"resolution"),"resolution");
                if (resolution==0) throw new IOException("Supply a positive integer for --resolution");
                int chromosomeCount = positive(FollowupSupport.required(options,"chromosomes"),"chromosomes");
                var spans = new HashMap<Integer,List<Span>>();
                var crossing = new HashSet<Integer>();
                long rows=0, included=0, collapsed=0;
                boolean wide=false;
                try (var reader=FollowupSupport.textReader(peaks)) {
                    int lineNumber=0;
                    for (String line; (line=reader.readLine())!=null;) {
                        lineNumber++;
                        int comment=line.indexOf('#');
                        String record=(comment<0 ? line : line.substring(0,comment)).strip();
                        if (record.isEmpty()) continue;
                        String[] fields=SPACE.split(record,4);
                        if (fields.length<3) throw new IOException("BED line " + lineNumber + " requires chromosome, start and end");
                        if (fields[0].equals(".") || fields[0].equals("NA") || fields[0].equalsIgnoreCase("null"))
                            throw new IOException("Missing chromosome on BED line " + lineNumber);
                        long start=exact(fields[1],"start on BED line " + lineNumber);
                        long end=exact(fields[2],"end on BED line " + lineNumber);
                        if (end<start) throw new IOException("Reversed BED interval on line " + lineNumber + ": end precedes start");
                        rows++;
                        int chr=autosome(fields[0],chromosomeCount);
                        if (chr==0) continue;
                        // The original floors an R double quotient before multiplying by the bin width.
                        long first=(long)Math.floor((double)start/resolution);
                        long last=(long)Math.floor((double)end/resolution);
                        long steps=last-first;
                        if (steps>Integer.MAX_VALUE) throw new IOException("BED line " + lineNumber +
                                " requires more than 2^31 - 1 bin steps for one peak. Original R cannot expand "
                                + "this interval. Check the coordinates or choose a coarser resolution");
                        if (steps>0) {
                            crossing.add(chr);
                            // R's seq.default returns only its first term for nearly equal physical endpoints.
                            double relativeDistance=(double)(steps*resolution)/(last*resolution);
                            if (relativeDistance<100*Math.ulp(1.0)) {
                                last=first;
                                collapsed++;
                            }
                        }
                        long exclusive=Math.multiplyExact(last+1,resolution);
                        if (exclusive>MAX_EXACT) throw new IOException("Output anchor end exceeds 2^53 on BED line "
                                + lineNumber + ". Use coordinates whose emitted bin ends fit the exact R integer range");
                        if (exclusive>Integer.MAX_VALUE) wide=true;
                        spans.computeIfAbsent(chr,ignored -> new ArrayList<>()).add(new Span(first,last+1));
                        included++;
                    }
                }
                requireCrossingPeaks(chromosomeCount,crossing);
                long unique=0;
                for (var entry:spans.entrySet()) {
                    List<Span> merged=merge(entry.getValue());
                    entry.setValue(merged);
                    for (Span span:merged) unique=Math.addExact(unique,span.pastLastBin()-span.firstBin());
                }
                // Each tab-delimited output row needs at least the bytes in "chr1\t0\t1\n".
                if (unique>Files.getFileStore(products).getUsableSpace()/9)
                    throw new IOException("The minimum space needed for " + unique + " anchor rows exceeds the free "
                            + "space in the output directory. Check peak coordinates, resolution or disk capacity");
                if (collapsed>0) warnings.add("For " + collapsed + " cross-bin peak rows, the R sequence tolerance "
                        + "treats the two bin starts as nearly equal and emits only the first bin.");
                if (wide) warnings.add("Some output anchor coordinates exceed the Java HPRep scorer's signed 32-bit "
                        + "coordinate range. Use a reader that supports these coordinates, such as the original R workflow.");
                try (var table=VariantScoreAnalysis.output(products,"anchors.txt","chr","start","end")) {
                    for (int k=0; k<chromosomeCount; k++) {
                        int chr=k+1;
                        for (Span span:spans.get(chr)) emit(table,chr,resolution,span);
                    }
                }
                manifest.put("source_peaks_sha256",FollowupSupport.hash(peaks));
                manifest.put("resolution_bp",resolution);
                manifest.put("autosomes",chromosomeCount);
                manifest.put("bed_rows",rows);
                manifest.put("included_peak_rows",included);
                manifest.put("ignored_other_chromosome_rows",rows-included);
                manifest.put("unique_anchor_bins",unique);
                manifest.put("exceeds_java_score_coordinate_range",wide);
                manifest.put("near_equal_cross_bin_peak_rows",collapsed);
                manifest.put("peak_end_rule","include the bin containing the supplied end coordinate");
            });
        } catch (RuntimeException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See hprep anchors --help.");
            return 2;
        }
    }

    private record Span(long firstBin, long pastLastBin) {}

    private static int positive(String value,String name) throws IOException {
        try {
            int number=Integer.parseInt(value);
            if (number>0) return number;
        } catch (NumberFormatException ignored) { /* Give a parameter-specific diagnostic. */ }
        throw new IOException("Supply a positive integer for --" + name);
    }

    private static long exact(String text,String field) throws IOException {
        try {
            long number=Long.parseLong(text);
            if (number>=0 && number<=MAX_EXACT) return number;
        } catch (NumberFormatException ignored) { /* Include the field and the exact supported range. */ }
        throw new IOException("Expected an integer between 0 and 2^53 inclusive for " + field + ", found " + text);
    }

    private static int autosome(String label,int maximum) {
        if (!label.startsWith("chr") || label.length()<4 || label.charAt(3)<'1' || label.charAt(3)>'9') return 0;
        int value=0;
        for (int i=3; i<label.length(); i++) {
            char ch=label.charAt(i);
            if (ch<'0' || ch>'9') return 0;
            long next=(long)value*10+(ch-'0');
            if (next>maximum) return 0;
            value=(int)next;
        }
        return value;
    }

    private static void requireCrossingPeaks(int chromosomes,Set<Integer> crossing) throws IOException {
        if (crossing.size()==chromosomes) return;
        for (int k=0; k<chromosomes; k++) {
            int chr=k+1;
            if (!crossing.contains(chr)) throw new IOException("chr" + chr + " has no peak spanning two or more " +
                    "resolution bins. The original HPRep helper cannot construct this chromosome's anchors. "
                    + "Check the input peaks, chromosome labels, resolution and requested autosome count");
        }
    }

    /** Merge overlapping or touching index spans so broad peaks need memory only for input intervals. */
    private static List<Span> merge(List<Span> spans) {
        spans.sort(Comparator.comparingLong(Span::firstBin).thenComparingLong(Span::pastLastBin));
        var merged=new ArrayList<Span>();
        long first=spans.get(0).firstBin(), past=spans.get(0).pastLastBin();
        for (int j=1; j<spans.size(); j++) {
            Span span=spans.get(j);
            if (span.firstBin()>past) {
                merged.add(new Span(first,past));
                first=span.firstBin();
                past=span.pastLastBin();
            } else {
                past=Math.max(past,span.pastLastBin());
            }
        }
        merged.add(new Span(first,past));
        return merged;
    }

    private static void emit(VariantScoreAnalysis.TableWriter table,int chr,long resolution,Span span) throws IOException {
        String name="chr"+chr;
        for (long bin=span.firstBin();bin<span.pastLastBin();bin++) table.printRecord(name,bin*resolution,(bin+1)*resolution);
    }
}
