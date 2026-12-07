/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.splicing;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.util.*;
import java.util.function.Consumer;

/** Quantify SUPPA event inclusion or isoform usage from a transcript-by-sample TPM matrix. */
public final class SuppaQuantification {
    private SuppaQuantification() {}

    public record Stats(int samples, int transcripts, int definitions, int rowsWritten, int missingEvents,
                        int missingIsoforms, long belowFilter, long zeroTotal, long nonfinitePsi) {}
    private record Definition(String id, String[] alternative, String[] total) {}

    /** Accumulate repetitive diagnostics under one message with a representative input row. */
    private static final class Notices {
        private final Map<String,Integer> counts = new LinkedHashMap<>();
        private final Map<String,String> examples = new LinkedHashMap<>();
        void note(String reason, String example) {
            counts.merge(reason,1,Integer::sum);
            examples.putIfAbsent(reason,example);
        }
        void send(Consumer<String> log) {
            counts.forEach((reason,n)->log.accept(reason+" Occurrences: "+n+". First: "+examples.get(reason)));
        }
    }

    /** Readers accept SUPPA's sample-only expression header and original five-column IOE/IOI.
     * IOE mode preserves source missing-transcript NA, threshold nan, list multiplicity and event ordering.
     * Isoform mode implements psiPerIsoform's expressed-transcript denominator and omits absent isoforms. */
    public static Stats quantify(BufferedReader expression, BufferedReader definitions, BufferedWriter psi,
                                 BufferedWriter eventTpm, boolean isoform, double minTotal,
                                 Consumer<String> warning) throws IOException {
        if (!Double.isFinite(minTotal) || minTotal<0 || (isoform && minTotal!=0))
            throw new IllegalArgumentException("Use a finite nonnegative event TPM threshold. Isoform mode uses zero.");
        var notes=new Notices();
        String[] samples=sampleHeader(expression.readLine());
        Map<String,double[]> values=readExpression(expression,samples.length,notes);
        List<Definition> rows=readDefinitions(definitions,isoform,notes);
        line(psi,samples);
        if(eventTpm!=null) line(eventTpm,samples);
        int written=0, absent=0, omitted=0;
        long low=0, zero=0, nonfinite=0;
        for(Definition row:rows) {
            if(isoform && !values.containsKey(row.alternative[0])) {
                omitted++;
                notes.note("Isoform absent from the expression matrix was omitted. Check exact transcript IDs.",row.id);
                continue;
            }
            double[] total=new double[samples.length], numerator=new double[samples.length];
            String missing=accumulate(row.total,values,total,isoform);
            if(isoform && missing!=null)
                notes.note("Isoform denominator uses only transcripts found in expression. Check IDs and annotation versions.",row.id+" / "+missing);
            boolean unavailable=!isoform && missing!=null;
            if(!unavailable) unavailable=accumulate(row.alternative,values,numerator,false)!=null;
            if(unavailable) {
                absent++;
                notes.note("Event with a missing transcript has NA in every sample. Match transcript IDs, including version suffixes.",row.id+" / "+missing);
            }
            psi.write(row.id);
            if(eventTpm!=null) eventTpm.write(row.id);
            for(int j=0;j<samples.length;j++) {
                String value="NA", expressionValue="NA";
                if(!unavailable) {
                    double t=total[j];
                    expressionValue=format(t);
                    double ratio;
                    if(t==0) {zero++;ratio=Double.NaN;}
                    else if(!isoform && !(t>=minTotal)) {low++;ratio=Double.NaN;}
                    else ratio=numerator[j]/t;
                    if(!Double.isFinite(ratio)) nonfinite++;
                    value=format(ratio);
                }
                psi.write('\t');psi.write(value);
                if(eventTpm!=null) {eventTpm.write('\t');eventTpm.write(expressionValue);}
            }
            psi.write('\n');if(eventTpm!=null) eventTpm.write('\n');
            written++;
        }
        notes.send(warning);
        if(zero>0 || low>0) warning.accept("Undefined PSI was retained as nan for "+zero+" zero-total and "+low+
                " below-threshold or undefined-total event/sample values. Inspect the event TPMs before comparing groups.");
        if(written==0) warning.accept("No inclusion rows were written. Check the requested event class and transcript IDs.");
        return new Stats(samples.length,values.size(),rows.size(),written,absent,omitted,low,zero,nonfinite);
    }

    private static String accumulate(String[] ids,Map<String,double[]> values,double[] result, boolean allowMissing) {
        String firstMissing=null;
        for(String id:ids) {
            double[] q=values.get(id);
            if(q==null) {
                if(!allowMissing) return id;
                if(firstMissing==null) firstMissing=id;
            } else for(int j=0;j<q.length;j++) result[j]+=q[j];
        }
        return firstMissing;
    }

    private static String[] sampleHeader(String header) throws IOException {
        if(header==null) throw new IOException("Empty expression matrix. Supply a header containing only sample names.");
        String[] columns=header.split("\t",-1);
        Set<String> distinct=new HashSet<>();
        for(String sample:columns) if(sample.isBlank() || !distinct.add(sample))
            throw new IOException("Provide a unique, nonblank sample-only expression header, without a transcript ID column label.");
        return columns;
    }

    private static Map<String,double[]> readExpression(BufferedReader in,int samples,Notices notes) throws IOException {
        Map<String,double[]> values=new HashMap<>();
        int n=1;
        for(String raw;(raw=in.readLine())!=null;) {
            n++;
            if(raw.startsWith("#")) continue;
            String[] f=raw.split("\t",-1);
            if(f.length<samples+1 || f[0].isBlank()) {
                notes.note("Malformed transcript row skipped. The header must contain sample names only.",Integer.toString(n));
                continue;
            }
            double[] v=new double[samples];
            try {
                for(int j=0;j<samples;j++) v[j]=number(f[j+1]);
            } catch(NumberFormatException exception) {
                notes.note("Expression row with an invalid number skipped. Supply numeric transcript TPMs.",f[0]);
                continue;
            }
            if(f.length>samples+1) notes.note("Extra expression fields ignored past the sample header. Verify sample ordering.",f[0]);
            if(Arrays.stream(v).anyMatch(x->!Double.isFinite(x) || x<0))
                notes.note("Nonfinite or negative input retained as in SUPPA. Verify TPMs before interpretation.",f[0]);
            if(values.put(f[0],v)!=null) notes.note("Duplicate expression ID used its last valid row. Resolve duplicates at the source.",f[0]);
        }
        if(values.isEmpty()) throw new IOException("No valid transcript expression rows. Use a sample-only header and transcript ID followed by one numeric TPM per sample.");
        return values;
    }

    private static List<Definition> readDefinitions(BufferedReader in,boolean isoform,Notices notes) throws IOException {
        String h=in.readLine();
        if(h==null) throw new IOException("Empty event file. Supply the .ioe or .ioi including its header.");
        String[] header=h.split("\t",-1);
        if(header.length<5 || !header[0].equals("seqname") || !header[1].equals("gene_id")
                || !Set.of("event_id","isoform_id").contains(header[2]) || !header[4].equals("total_transcripts"))
            throw new IOException("Expected the five-column SUPPA event or isoform header.");
        if(isoform && !header[2].equals("isoform_id")) throw new IOException("Isoform mode needs an IOI file generated from the GTF.");
        List<Definition> list=new ArrayList<>();
        Set<String> seen=new HashSet<>();
        int n=1;
        for(String raw;(raw=in.readLine())!=null;) {
            n++;
            if(raw.startsWith("#")) continue;
            String[] f=raw.split("\t",-1);
            if(f.length<5 || Arrays.stream(f,0,5).anyMatch(String::isBlank)) {
                notes.note("Malformed definition skipped. Restore all five IOE/IOI columns.",Integer.toString(n));
                continue;
            }
            String[] alt=f[3].split(",",-1), total=f[4].split(",",-1);
            Set<String> unique=new HashSet<>(Arrays.asList(total));
            if(!unique.containsAll(Arrays.asList(alt)) || (isoform && alt.length!=1)) {
                notes.note("Invalid inclusion list skipped. Check membership in the total transcripts.",f[2]);
                continue;
            }
            if(!isoform && !seen.add(f[2])) {
                notes.note("Duplicate event ID skipped after its first valid row. Review combined annotations.",f[2]);
                continue;
            }
            if(unique.size()!=total.length || new HashSet<>(Arrays.asList(alt)).size()!=alt.length)
                notes.note("Repeated transcript within a list counted with its original multiplicity. Verify the event definition.",f[2]);
            list.add(new Definition(f[2],alt,total));
        }
        if(!isoform) list.sort(Comparator.comparing(Definition::id));
        return list;
    }

    private static double number(String raw) {
        String value=raw.strip();
        return switch(value.toLowerCase(Locale.ROOT)) {
            case "nan","+nan","-nan" -> Double.NaN;
            case "inf","+inf","infinity","+infinity" -> Double.POSITIVE_INFINITY;
            case "-inf","-infinity" -> Double.NEGATIVE_INFINITY;
            default -> Double.parseDouble(value);
        };
    }
    private static String format(double value) {
        if(Double.isNaN(value)) return "nan";
        if(value==Double.POSITIVE_INFINITY) return "inf";
        if(value==Double.NEGATIVE_INFINITY) return "-inf";
        return Double.toString(value);
    }
    private static void line(BufferedWriter out,String[] fields) throws IOException {
        out.write(String.join("\t",fields));out.write('\n');
    }
}
