package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Summarizes aligned post-extraction count matrices produced by hdp. */
final class HdpNative {
    private HdpNative() {}

    static final String HELP = "hdp summarize --category-counts FILE[.gz] --dp-counts FILE[.gz] --out NEW";
    static final Set<String> OPTIONS = Set.of("category-counts", "dp-counts");

    static Map<String,Object> run(Map<String,String> opts, Path products) throws IOException {
        Path categories = Path.of(FollowupSupport.required(opts, "category-counts"));
        Path dps = Path.of(FollowupSupport.required(opts, "dp-counts"));
        Summary profiles = summarize(categories, products.resolve("category-distributions.tsv"), true, null);
        if (!profiles.groups().get(0).equals("0")) throw new IOException("The first aligned component must be 0 (unassigned).");
        Summary exposures = summarize(dps, products.resolve("dp-distributions.tsv"), false, profiles);
        double prop = decimal(1 - profiles.firstMass() / profiles.totalMass(), 1000);
        try (BufferedWriter w = Files.newBufferedWriter(products.resolve("summary.tsv"))) {
            w.write("draws\tcomponents\tproportion_explained\n");
            w.write(profiles.draws()+"\t"+(profiles.groups().size()-1)+"\t"+prop+"\n");
        }
        long insufficient = profiles.insufficient() + exposures.insufficient();
        List<String> warnings = new ArrayList<>();
        if (insufficient>0) warnings.add(insufficient+" posterior cells have fewer than two finite draws. Their 95% limits are NaN.");
        if (Double.isNaN(prop)) warnings.add("No category count mass was present. The explained proportion is NaN.");
        return Map.of("draws", profiles.draws(), "components", profiles.groups().size()-1, "categories", profiles.columns(),
                      "dps", exposures.groups().size(), "insufficient_interval_cells", insufficient, "warnings", warnings);
    }

    private record Summary(List<String> groups, int draws, int columns, double firstMass, double totalMass, long insufficient) {}

    private static Summary summarize(Path input, Path output, boolean categories, Summary profiles) throws IOException {
        String axis = categories ? "component" : "dp";
        try (BufferedReader r = FollowupSupport.textReader(input); BufferedWriter w = Files.newBufferedWriter(output)) {
            String header = r.readLine();
            if (header==null) throw new IOException("Missing "+axis+" posterior count header in "+input);
            String[] fields = header.split("\t",-1);
            if (fields.length<3 || !fields[0].equals(axis) || !fields[1].equals("draw"))
                throw new IOException("Expected "+axis+", draw and ordered count columns in "+input);
            List<String> labels = List.of(Arrays.copyOfRange(fields, 2, fields.length));
            if (labels.contains("") || new HashSet<>(labels).size()!=labels.size())
                throw new IOException("Count-axis labels must be nonempty and unique in "+input);
            if (!categories && !profiles.groups().equals(labels))
                throw new IOException("DP count columns must match the category table's aligned components in order, including 0.");
            String valueAxis = categories ? "category" : "component";
            w.write(axis+"\t"+valueAxis+"\tvalid_draws\tmean\tlower95\tupper95\n");
            Set<String> ids = new LinkedHashSet<>();
            List<double[]> draws = new ArrayList<>();
            String id = null;
            int drawCount = categories ? -1 : profiles.draws();
            long insufficient = 0;
            double mass = 0, firstMass = 0, totalMass = 0;
            for (String line=r.readLine(); ; line=r.readLine()) {
                String[] row = line==null ? null : line.split("\t",-1);
                if (row!=null && row.length!=fields.length) throw new IOException("Unequal count-table widths in "+input);
                if (row==null || !row[0].equals(id)) {
                    if (id!=null) {
                        if (drawCount<0) drawCount=draws.size();
                        if (draws.size()!=drawCount) throw new IOException("Unequal draw counts for "+axis+" "+id+" in "+input);
                        insufficient+=writeGroup(w, id, labels, draws);
                        double averageMass=mass/drawCount;
                        if (ids.size()==1) firstMass=averageMass;
                        totalMass+=averageMass;
                        draws.clear();
                    }
                    if (row==null) break;
                    id=row[0];
                    if (id.isEmpty() || !ids.add(id)) throw new IOException("Group identifiers must be nonempty and contiguous in "+input);
                    mass=0;
                }
                if (!row[1].equals(Integer.toString(draws.size()+1)))
                    throw new IOException("Expected draw "+(draws.size()+1)+" for "+axis+" "+id+" in "+input);
                double sum=0;
                double[] counts=new double[labels.size()];
                for (int col=0;col<counts.length;col++) {
                    String s=row[col+2];
                    if (s.equals("NA") || s.equals("NaN")) { counts[col]=Double.NaN; continue; }
                    try { counts[col]=Double.parseDouble(s); }
                    catch (NumberFormatException e) { throw new IOException("Invalid count at "+id+", draw "+row[1]+", "+labels.get(col), e); }
                    if (!Double.isFinite(counts[col]) || counts[col]<0) throw new IOException("Counts must be nonnegative and finite, NA or NaN.");
                    sum+=counts[col];
                }
                if (!Double.isFinite(sum)) throw new IOException("Posterior count sum exceeds supported range at "+axis+" "+id);
                mass+=sum;
                for (int col=0;col<counts.length;col++) counts[col]/=sum;
                draws.add(counts);
            }
            if (ids.isEmpty()) throw new IOException("No posterior draws in "+input);
            return new Summary(List.copyOf(ids), drawCount, labels.size(), firstMass, totalMass, insufficient);
        }
    }

    private static long writeGroup(BufferedWriter w, String id, List<String> labels, List<double[]> draws) throws IOException {
        double[] values=new double[draws.size()];
        long insufficient=0;
        for (int col=0;col<labels.size();col++) {
            int size=0;
            double sum=0, error=0;
            for (double[] draw:draws) {
                double x=draw[col];
                if (!Double.isNaN(x)) {
                    values[size++]=x;
                    double adjusted=x-error, next=sum+adjusted;
                    error=(next-sum)-adjusted;
                    sum=next;
                }
            }
            double lower=Double.NaN, upper=Double.NaN;
            if (size>1) {
                Arrays.sort(values,0,size);
                int gap=(int)Math.max(1,Math.min(size-1,Math.rint(size*.95)));
                int best=0;
                for (int start=1;start<size-gap;start++)
                    if (values[start+gap]-values[start]<values[best+gap]-values[best]) best=start;
                lower=decimal(values[best], 10000);
                upper=decimal(values[best+gap], 10000);
            } else insufficient++;
            w.write(id+"\t"+labels.get(col)+"\t"+size+"\t"+(sum/size)+"\t"+lower+"\t"+upper+"\n");
        }
        return insufficient;
    }

    // Compare the actual adjacent decimal grid points, including an even last digit on exact ties.
    private static double decimal(double x, int scale) {
        if (!Double.isFinite(x)) return x;
        double scaled=x*scale, i=Math.floor(scaled), low=i/scale, high=Math.ceil(scaled)/scale;
        double down=x-low, up=high-x;
        return up<down || (up==down && ((long)i & 1)!=0) ? high : low;
    }
}
