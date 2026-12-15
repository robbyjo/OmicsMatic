/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

/** Log-rank cutpoint search used by survminer 0.4.9 and maxstat 0.7-25. */
final class RSurvivalCutpoint {
    static final Set<String> OPTIONS = Set.of("input","time","event","markers","id","minprop","out");
    static final String HELP = """
            r-survival cutpoint --input TSV[.gz] --time COLUMN --event COLUMN --markers X[,Y] --out NEW
              --minprop FRACTION controls candidate group sizes (default 0.1; P087 used 0.25).
              Fit each numeric marker separately on complete observations. Code event as 1 and censoring as 0.
              Write cutpoints.tsv, candidate statistics and risk groups (low <= cutpoint, high > cutpoint).
              Optional --id COLUMN preserves user row identifiers. The published search computes no cutoff P value.
            """;
    private RSurvivalCutpoint() {}

    private record Row(String id, double time, double event, double[] values) {}
    private record Point(double value, int lowN, double statistic) {}
    private record Fit(int size, Point winner, List<Point> candidates) {}

    private static final class Sum {
        private double sum, remainder;
        void add(double value) {
            double next = sum+value;
            remainder += Math.abs(sum)>=Math.abs(value) ? (sum-next)+value : (value-next)+sum;
            sum=next;
        }
        double value() { return sum+remainder; }
    }

    private static boolean missing(String value) {
        return value.isEmpty() || value.equals("NA") || value.equals("NaN") || value.equals(".");
    }
    private static double outcome(String raw, String label) throws IOException {
        if (missing(raw)) return Double.NaN;
        return AnalysisFileSupport.number(raw,label);
    }

    private static Fit fit(List<Row> complete, int marker, double minprop) throws IOException {
        int n=complete.size();
        if (n<2) throw new IOException("Fewer than two complete survival observations");
        var byTime=new ArrayList<>(complete);
        byTime.sort(Comparator.comparingDouble(Row::time));
        var scores=new IdentityHashMap<Row,Double>();
        var cumulative=new Sum();
        for (int i=0; i<n;) {
            int end=i+1;
            while (end<n && byTime.get(end).time()==byTime.get(i).time()) end++;
            // exactRankTests irank gives every tied time its largest rank, indexed from one.
            int denominator=n-end+1;
            for (int j=i; j<end; j++) cumulative.add(byTime.get(j).event()/denominator);
            for (int j=i; j<end; j++) {
                Row row=byTime.get(j);
                scores.put(row,row.event()-cumulative.value());
            }
            i=end;
        }
        var ordered=new ArrayList<>(complete);
        ordered.sort(Comparator.comparingDouble(row -> row.values()[marker]));
        var total=new Sum();
        var squares=new Sum();
        for (var row : ordered) {
            double value=scores.get(row);
            total.add(value);
            squares.add(value*value);
        }
        double ss=total.value();
        double varianceTerm=n*squares.value()-ss*ss;
        if (!(varianceTerm>0)) throw new IOException("Log-rank scores have zero variance. Check observed events");
        var running=new Sum();
        var points=new ArrayList<Point>();
        int minimum=Math.max(1,(int)Math.floor(n*minprop));
        int maximum=(int)Math.floor(n*(1-minprop));
        for (int i=0; i<n; i++) {
            Row current=ordered.get(i);
            running.add(scores.get(current));
            int m=i+1;
            if (m==n || m<minimum || m>maximum || ordered.get(m).values()[marker]==current.values()[marker]) continue;
            double variance=(double)m*(n-m)/((double)n*n*(n-1))*varianceTerm;
            double expected=(double)m/n*ss;
            double statistic=Math.abs((running.value()-expected)/Math.sqrt(variance));
            points.add(new Point(current.values()[marker],m,statistic));
        }
        // cmaxstat drops the last potential split when both proportion boundaries are unrestricted.
        if (minprop==0 && !points.isEmpty()) points.remove(points.size()-1);
        if (points.isEmpty()) throw new IOException("No distinct marker split satisfies minprop");
        Point winner=points.get(0);
        for (var point : points) if (point.statistic()>winner.statistic()) winner=point;
        return new Fit(n,winner,points);
    }

    static void run(Map<String,String> options, Path out, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        var input=AnalysisFileSupport.input(options,"input");
        String time=FollowupSupport.required(options,"time");
        String event=FollowupSupport.required(options,"event");
        String[] markers=FollowupSupport.required(options,"markers").split(",",-1);
        for (int i=0; i<markers.length; i++) markers[i]=markers[i].strip();
        var markerNames=new LinkedHashSet<>(Arrays.asList(markers));
        if (markerNames.size()!=markers.length || markerNames.contains("")) throw new IOException("Supply distinct marker column names");
        String id=options.get("id");
        var required=new LinkedHashSet<>(markerNames);
        required.add(time);
        required.add(event);
        if (id!=null) required.add(id);
        double minprop=AnalysisFileSupport.number(options.getOrDefault("minprop","0.1"),"minprop");
        if (minprop<0 || minprop>0.5) throw new IOException("Choose --minprop between zero and one half");
        var nonnumeric=new boolean[markers.length];
        var rows=new ArrayList<Row>();
        try (var table=AnalysisFileSupport.open(input.path(),required.toArray(String[]::new))) {
            for (var row : table) {
                if (!row.isConsistent()) throw new IOException("Unexpected field count at row "+row.getRecordNumber());
                double t=outcome(row.get(time).strip(),time);
                double e=outcome(row.get(event).strip(),event);
                if (Double.isFinite(e) && e!=0 && e!=1) throw new IOException("Expected event 0 or 1 at row "+row.getRecordNumber());
                double[] values=new double[markers.length];
                for (int j=0; j<markers.length; j++) {
                    String raw=row.get(markers[j]).strip();
                    try {
                        values[j]=missing(raw) ? Double.NaN : Double.parseDouble(raw);
                    } catch (NumberFormatException ex) {
                        values[j]=Double.NaN;
                        nonnumeric[j]=true;
                    }
                    if (Double.isInfinite(values[j])) throw new IOException("Nonfinite marker "+markers[j]+" at row "+row.getRecordNumber());
                }
                rows.add(new Row(id==null ? Long.toString(row.getRecordNumber()) : row.get(id),t,e,values));
            }
        }
        int fitted=0;
        try (var results=VariantScoreAnalysis.output(out,"cutpoints.tsv","marker","n","omitted","cutpoint","statistic","n_low","n_high");
             var candidates=VariantScoreAnalysis.output(out,"candidates.tsv","marker","cutpoint","n_low","n_high","statistic");
             var assignments=VariantScoreAnalysis.output(out,"groups.tsv","marker","row","id","group","used_in_fit")) {
            for (int j=0; j<markers.length; j++) {
                String marker=markers[j];
                if (nonnumeric[j]) {
                    warnings.add("Omitted nonnumeric marker "+marker+". Supply a numeric column to fit it.");
                    continue;
                }
                var complete=new ArrayList<Row>();
                for (var row : rows) {
                    if (Double.isFinite(row.time()) && Double.isFinite(row.event()) && Double.isFinite(row.values()[j])) complete.add(row);
                }
                Fit fit;
                try { fit=fit(complete,j,minprop); }
                catch (IOException ex) { throw new IOException(marker+": "+ex.getMessage(),ex); }
                Point selected=fit.winner();
                int omitted=rows.size()-fit.size();
                if (omitted>0) warnings.add(marker+" omitted "+omitted+" rows with a missing outcome or marker.");
                results.printRecord(marker,fit.size(),omitted,selected.value(),selected.statistic(),selected.lowN(),fit.size()-selected.lowN());
                for (var p : fit.candidates()) candidates.printRecord(marker,p.value(),p.lowN(),fit.size()-p.lowN(),p.statistic());
                for (int i=0; i<rows.size(); i++) {
                    Row row=rows.get(i);
                    double value=row.values()[j];
                    boolean used=Double.isFinite(value) && Double.isFinite(row.time()) && Double.isFinite(row.event());
                    String group=Double.isNaN(value) ? "NA" : (value<=selected.value() ? "low" : "high");
                    assignments.printRecord(marker,i+1,row.id(),group,used);
                }
                fitted++;
            }
        }
        if (fitted==0) throw new IOException("Supply at least one numeric marker column");
        manifest.put("minprop",minprop);
        manifest.put("markers_fitted",fitted);
        manifest.put("score_method","LogRank");
        manifest.put("p_method","none");
        manifest.put("input_sha256",input.sha256());
        input.check();
    }
}
