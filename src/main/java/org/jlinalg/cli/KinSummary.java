/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Native equivalent of getRelatable, IBDstates and mergeRelatable in KIN. */
final class KinSummary {
    private KinSummary() { }

    private enum Model {
        UN("un","Unrelated",0), DEG5("deg5","Unrelated",0), DEG4("deg4","Unrelated",0),
        DEG3("deg3","Third Degree",1), GR("gr","Second Degree",2), HSIB("hsib","Second Degree",2),
        AVU("avu","Second Degree",2), SIB("sib","Siblings",3), PC("pc","Parent-Child",3), ID("id","Identical",4);
        final String code, label;
        final int group;
        Model(String code, String label, int group) { this.code=code; this.label=label; this.group=group; }
    }
    private static final List<Model> MODELS = List.of(Model.values());
    private static final List<List<Model>> WITHIN = List.of(List.of(Model.DEG4, Model.DEG5, Model.UN),
        List.of(Model.DEG3), List.of(Model.GR, Model.HSIB, Model.AVU), List.of(Model.PC, Model.SIB), List.of(Model.ID));
    private static final List<String> RAW_HEADER = List.of("","pair","relatedness","second_guess","loglik_ratio",
        "withinDeg_second_guess","withinDeg_ll");
    private static final List<String> FINAL_HEADER = List.of("","Pair","Relatedness","Second Guess","Log Likelihood Ratio",
        "Within Degree Second Guess","Within Degree Log Likelihood Ratio","k0","k1","k2","IBD Length","IBD Number");
    private record Ranking(Model best, Model other, Model within, double difference, double withinDifference) { }
    private record States(double k0, double k1, double k2, int length, int segments) { }
    private record Row(String pair, Ranking rank, States states, List<String> diagnostics) { }

    static void run(Path input, Path targets, Path work, Map<String,Object> manifest) throws IOException {
        Map<String,String> hashes = new TreeMap<>();
        hashes.put("targets",FollowupSupport.hash(targets));
        List<String> samples = new ArrayList<>();
        Set<String> seen = new HashSet<>();
        for (String line : Files.readAllLines(targets)) {
            String text=line.strip();
            int start=0, end=text.length();
            while (start<end && "[]'".indexOf(text.charAt(start))>=0) start++;
            while (end>start && "[]'".indexOf(text.charAt(end-1))>=0) end--;
            String name=text.substring(start,end);
            if (name.isBlank() || name.equals(".") || name.equals("..") || name.contains("_._") ||
                    name.chars().anyMatch(c -> Character.isISOControl(c) || c=='/' || c=='\\') || !seen.add(name))
                throw new IOException("Empty, duplicate or ambiguous KIN sample identifier in " + targets + ": " + name);
            samples.add(name);
        }
        if (samples.size()<2) throw new IOException("KIN requires at least two distinct sample identifiers");
        List<Row> rows = new ArrayList<>();
        for (int i=0; i<samples.size(); i++) {
            for (int j=i+1; j<samples.size(); j++) {
                String pair = samples.get(i)+"_._"+samples.get(j);
                List<String> notes = new ArrayList<>();
                String lik = "likfiles/"+pair+".csv";
                Path lf = fingerprint(input,lik,hashes);
                double[] likelihoods = readLikelihood(lf);
                Ranking rank = rank(likelihoods,notes);
                String tail = "/pw_"+pair+"/rel_"+rank.best.code+".csv";
                Path gamma = fingerprint(input,"gammafiles"+tail,hashes);
                Path path = fingerprint(input,"resfiles"+tail,hashes);
                States states = readStates(gamma,path,notes);
                rows.add(new Row(pair,rank,states,notes));
            }
        }
        writeReports(work, rows);
        if (!hashes.get("targets").equals(FollowupSupport.hash(targets))) throw new IOException("Targets changed during summarization");
        for (var e : hashes.entrySet()) {
            if (!e.getKey().equals("targets") && !e.getValue().equals(FollowupSupport.hash(input.resolve(e.getKey()))))
                throw new IOException("Input changed during summarization: "+e.getKey());
        }
        manifest.put("targets",samples.size());
        manifest.put("pairs",rows.size());
        manifest.put("input_sha256",hashes);
        manifest.put("pairs_with_diagnostics",rows.stream().filter(r -> !r.diagnostics.isEmpty()).count());
    }

    private static Path fingerprint(Path root, String relative, Map<String,String> hashes) throws IOException {
        Path path = root.resolve(relative);
        hashes.put(relative,FollowupSupport.hash(path));
        return path;
    }

    private static String data(String line) {
        int comment = line.indexOf('#');
        return (comment<0 ? line : line.substring(0,comment)).strip();
    }

    private static double number(String cell, Path file) throws IOException {
        String value = cell.strip();
        return switch (value.toLowerCase(Locale.ROOT)) {
            case "nan","+nan","-nan" -> Double.NaN;
            case "-inf","-infinity" -> Double.NEGATIVE_INFINITY;
            case "inf","+inf","infinity","+infinity" -> Double.POSITIVE_INFINITY;
            default -> {
                try { yield Double.parseDouble(value); }
                catch (NumberFormatException e) { throw new IOException("Invalid number in "+file+": "+value,e); }
            }
        };
    }

    private static double[] readLikelihood(Path path) throws IOException {
        double[] values = new double[MODELS.size()];
        int n=0;
        try (var in=Files.newBufferedReader(path)) {
            for (String line; (line=in.readLine())!=null;) {
                String record=data(line);
                if (record.isEmpty()) continue;
                for (String cell:record.split(",",-1)) {
                    if (n==values.length) throw new IOException("Expected ten model likelihoods in "+path);
                    values[n++]=number(cell,path);
                }
            }
        }
        if (n!=values.length) throw new IOException("Expected ten model likelihoods in "+path+", got "+n);
        return values;
    }

    private static Ranking rank(double[] likelihood, List<String> notes) {
        // pandas orders NaNs after values even for descending numeric sorts.
        Comparator<Model> byLikelihood = (a,b) -> {
            double x=likelihood[a.ordinal()], y=likelihood[b.ordinal()];
            if (Double.isNaN(x) || Double.isNaN(y)) return Boolean.compare(Double.isNaN(x),Double.isNaN(y));
            return x==y ? 0 : Double.compare(y,x);
        };
        List<Model> ranked = MODELS.stream().sorted(byLikelihood).toList();
        Model best = ranked.get(0);
        List<Model> outside = ranked.stream().filter(model -> model.group!=best.group).toList();
        Model other = outside.get(0);
        List<Model> inside = WITHIN.get(best.group).stream().sorted(byLikelihood).toList();
        Model within=inside.size()>1 ? inside.get(1) : null;
        if (Arrays.stream(likelihood).noneMatch(Double::isFinite)) notes.add("no-finite-model-likelihood");
        else if (Arrays.stream(likelihood).anyMatch(Double::isNaN)) notes.add("NaN-model-likelihood");
        if (byLikelihood.compare(best,ranked.get(1))==0) notes.add("tied-best-model");
        if (outside.size()>1 && byLikelihood.compare(other,outside.get(1))==0) notes.add("tied-outside-degree-runner-up");
        if (within!=null && ((byLikelihood.compare(inside.get(0),within)==0) ||
                (inside.size()>2 && byLikelihood.compare(within,inside.get(2))==0))) notes.add("tied-within-degree");
        return new Ranking(best,other,within,likelihood[best.ordinal()]-likelihood[other.ordinal()],
                within==null ? Double.NaN : likelihood[inside.get(0).ordinal()]-likelihood[within.ordinal()]);
    }

    private static States readStates(Path gamma,Path path,List<String> notes) throws IOException {
        double[] sums = new double[3];
        int windows=0, pathSize=0, ibd=0, starts=0;
        boolean previous=false, sentinel=false, anomalous=false;
        try (var in=Files.newBufferedReader(gamma)) {
            for (String line; (line=in.readLine())!=null;) {
                String record=data(line);
                if (record.isEmpty()) continue;
                String[] cols=record.split(",",-1);
                if (cols.length!=3) throw new IOException("Expected three posterior columns in "+gamma);
                for (int k=0;k<3;k++) {
                    double x=number(cols[k],gamma);
                    sums[k]+=x;
                    if (x==-9) sentinel=true;
                    else if (!Double.isFinite(x) || x<0 || x>1+1e-9) anomalous=true;
                }
                windows++;
            }
        }
        if (windows<2) throw new IOException("KIN's posterior summary requires a multi-row, three-column matrix in "+gamma);
        try (var in=Files.newBufferedReader(path)) {
            for (String line; (line=in.readLine())!=null;) {
                String record=data(line);
                if (record.isEmpty()) continue;
                double x=number(record,path);
                if (x==-9) sentinel=true;
                else if (x!=0.75 && x!=1 && x!=0.5) anomalous=true;
                boolean one=x==0.75;
                if (one) { ibd++; if (!previous) starts++; }
                previous=one;
                pathSize++;
            }
        }
        if (windows!=pathSize) throw new IOException("Different numbers of posterior and Viterbi windows for "+path);
        double sum=sums[0]+sums[1]+sums[2];
        if (sentinel) notes.add("source-minus-nine-sentinel");
        if (anomalous || !Double.isFinite(sum) || sum==0) notes.add("nonstandard-posterior-or-state");
        if (ibd==0) notes.add("no-IBD1-windows");
        // np.split(empty, []) returns a single empty array in the original IBDstates.
        return new States(sums[1]/sum,sums[0]/sum,sums[2]/sum,ibd,Math.max(1,starts));
    }

    private static void writeReports(Path work,List<Row> rows) throws IOException {
        Map<String,Long> observations=new TreeMap<>();
        for (Row row:rows) for (String note:row.diagnostics) observations.merge(note,1L,Long::sum);
        try (var raw=Files.newBufferedWriter(work.resolve("relatable_allLikelihoods_fil0.csv"));
             var added=Files.newBufferedWriter(work.resolve("IBDadded.csv"));
             var report=Files.newBufferedWriter(work.resolve("KIN_results.csv"));
             var diag=Files.newBufferedWriter(work.resolve("pair-diagnostics.tsv"))) {
            record(raw,',',RAW_HEADER);
            record(added,',',FINAL_HEADER);
            record(report,'\t',FINAL_HEADER);
            record(diag,'\t',List.of("pair","observation"));
            for (int i=0;i<rows.size();i++) {
                Row row=rows.get(i);
                Ranking r=row.rank;
                States s=row.states;
                String index=Integer.toString(i);
                List<String> base=List.of(index,row.pair,r.best.code,r.other.code,value(r.difference),
                        r.within==null ? "" : r.within.code,value(r.withinDifference));
                record(raw,',',base);
                var detail=new ArrayList<>(base);
                detail.addAll(List.of(value(s.k0),value(s.k1),value(s.k2),Integer.toString(s.length),Integer.toString(s.segments)));
                record(added,',',detail);
                boolean showWithin=r.within!=null && r.best.group!=0 && r.best.group!=2;
                record(report,'\t',List.of(index,row.pair,r.best.label,r.other.label,rounded(r.difference),
                        showWithin ? r.within.label : "",showWithin ? value(r.withinDifference) : "",
                        rounded(s.k0),rounded(s.k1),rounded(s.k2),Integer.toString(s.length),Integer.toString(s.segments)));
                for (String note:row.diagnostics) record(diag,'\t',List.of(row.pair,note));
            }
        }
        if (!observations.isEmpty()) {
            var warning=new StringBuilder("# KIN pair diagnostics\n\nSee pair-diagnostics.tsv for the affected pair identifiers.\n\n");
            observations.forEach((note,count) -> warning.append("- ").append(note).append(" (").append(count).append(" pairs)\n"));
            if (observations.containsKey("no-finite-model-likelihood") || observations.containsKey("source-minus-nine-sentinel"))
                warning.append("\nA pair with no finite likelihoods or -9 source states has no supported relationship call. Check overlap and rerun inference with enough usable windows. Sentinel values can produce numerical-looking k estimates.\n");
            if (observations.keySet().stream().anyMatch(note -> note.startsWith("tied-")))
                warning.append("\nInspect all ten model likelihoods for tied pairs. Java uses the input model order for a tied best or outside-degree choice and the declared subgroup order for within-degree ties. The original Python program builds outside-degree candidates from a set, so a tied runner-up label can vary between processes.\n");
            if (observations.containsKey("no-IBD1-windows"))
                warning.append("\nAn IBD Length of 0 and IBD Number of 1 is the original convention for zero observed IBD1 windows. Check the original window coordinates when interpreting tract counts.\n");
            if (observations.containsKey("nonstandard-posterior-or-state") || observations.containsKey("NaN-model-likelihood"))
                warning.append("\nInspect the original likelihoods, posterior and path files for nonfinite values and nonstandard states before interpreting summary statistics.\n");
            Files.writeString(work.resolve("WARNINGS.md"),warning);
        }
    }

    private static String value(double d) {
        if (Double.isNaN(d)) return "";
        if (d==Double.NEGATIVE_INFINITY) return "-inf";
        if (d==Double.POSITIVE_INFINITY) return "inf";
        return Double.toString(d);
    }

    private static String rounded(double d) { return value(Double.isFinite(d) ? Math.rint(d*1000.0)/1000.0 : d); }

    static void record(Writer out,char separator,List<String> fields) throws IOException {
        for (int i=0;i<fields.size();i++) {
            if (i>0) out.write(separator);
            String field=fields.get(i);
            if (field.indexOf(separator)>=0 || field.indexOf('"')>=0 || field.indexOf('\n')>=0 || field.indexOf('\r')>=0) {
                out.write('"');
                out.write(field.replace("\"","\"\""));
                out.write('"');
            } else out.write(field);
        }
        out.write('\n');
    }
}
