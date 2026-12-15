/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.cli.VariantScoreAnalysis.TableWriter;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;
import org.apache.commons.math3.random.MersenneTwister;

final class MatlabBootci {
    private MatlabBootci() {}
    static final Set<String> OPTIONS=Set.of("input","values","group","nboot","alpha","type","seed","indices","out");
    static final String HELP="""
            matlab bootci --input TSV[.gz] --values COLUMN[,COLUMN...] --out NEW
              [--group COLUMN] [--nboot 1000] [--alpha 0.05] [--type bca|per|cper|norm]
              [--seed UNSIGNED32 | --indices TSV]
              Bootstraps arithmetic means within each group. Selected columns share resampled rows.
              Optional indices file: group, replicate (1-based), indices (comma-separated 1-based rows).
              Writes intervals.tsv and bootstat.tsv. Supply finite values for every selected column.
            """;

    static void run(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path input=Path.of(FollowupSupport.required(opts,"input"));
        List<String> values=Arrays.stream(FollowupSupport.required(opts,"values").split(",",-1)).map(String::strip).toList();
        var columns=new ArrayList<>(values);
        String group=opts.get("group");
        if(group!=null) columns.add(group);
        if(columns.stream().anyMatch(String::isEmpty) || new HashSet<>(columns).size()!=columns.size())
            throw new IOException("Select distinct, nonempty value and group columns");
        int nboot=Integer.parseInt(opts.getOrDefault("nboot","1000"));
        double alpha=Double.parseDouble(opts.getOrDefault("alpha","0.05"));
        if(nboot<2 || !(alpha>0 && alpha<1)) throw new IOException("Use at least two resamples and alpha in (0,1)");
        if((long)nboot*(values.size()+1L)>Runtime.getRuntime().maxMemory()/16)
            throw new IOException("Bootstrap results exceed available heap; reduce resamples or columns, or increase Java -Xmx");
        String type=opts.getOrDefault("type","bca");
        if(!Set.of("bca","per","cper","norm").contains(type)) throw new IOException("Use bca, per, cper or norm for the mean interval");
        if(opts.containsKey("indices") && opts.containsKey("seed")) throw new IOException("Use either supplied indices or a seed");
        long seed=Long.parseLong(opts.getOrDefault("seed","0"));
        if(seed<0 || seed>0xffffffffL) throw new IOException("Seed must be in 0..4294967295");
        var rng=new MersenneTwister((int)(seed==0?5489:seed));
        Map<String,List<double[]>> groups=new LinkedHashMap<>();
        try(var table=IntogenTables.open(input,columns)){
            for(var row:table){
                if(!row.isConsistent()) throw new IOException("Wrong number of fields in row "+row.getRecordNumber());
                String key=group==null?"all":row.get(group);
                if(key.isBlank()) throw new IOException("Empty group at row "+row.getRecordNumber());
                double[] vector=new double[values.size()];
                for(int j=0;j<vector.length;j++){
                    vector[j]=IntogenTables.numeric(row.get(values.get(j)));
                    if(!Double.isFinite(vector[j])) throw new IOException("Nonfinite "+values.get(j)+" in row "+row.getRecordNumber()+". Review missing values and choose the intended complete observations.");
                }
                groups.computeIfAbsent(key,k->new ArrayList<>()).add(vector);
            }
        }
        if(groups.isEmpty()) throw new IOException("The input contains no observations");
        Path drawPath=opts.containsKey("indices")?Path.of(opts.get("indices")):null;
        try(CSVParser drawTable=drawPath==null?null:IntogenTables.open(drawPath,List.of("group","replicate","indices"));
            var ci=VariantScoreAnalysis.output(dir,"intervals.tsv","group","variable","n","nboot","type","alpha","mean","lower","upper","z0","acceleration");
            var boot=VariantScoreAnalysis.output(dir,"bootstat.tsv","group","replicate","variable","mean")){
            Iterator<CSVRecord> draws=drawTable==null?null:drawTable.iterator();
            for(var entry:groups.entrySet())
                analyze(entry.getKey(),entry.getValue(),values,nboot,alpha,type,rng,draws,ci,boot,warnings);
            if(draws!=null && draws.hasNext()) throw new IOException("Extra rows in the supplied bootstrap indices");
        }
        manifest.put("input_sha256",FollowupSupport.hash(input));
        manifest.put("groups",groups.size());
        manifest.put("resamples_per_group",nboot);
        if(drawPath!=null) manifest.put("index_file_sha256",FollowupSupport.hash(drawPath));
        else manifest.put("uniform_stream","MT19937 53-bit uniform, seed "+seed+"; zero initializes with 5489");
    }

    private static void analyze(String group, List<double[]> observations, List<String> variables, int nboot,
                                double alpha, String type, MersenneTwister rng, Iterator<CSVRecord> draws,
                                TableWriter ci, TableWriter boot, List<String> warnings) throws IOException {
        int n = observations.size();
        double[][] columns = new double[variables.size()][n];
        double[][] stats = new double[variables.size()][nboot];
        for (int i = 0; i < n; i++) {
            double[] row = observations.get(i);
            for (int j = 0; j < columns.length; j++) columns[j][i] = row[j];
        }
        int[] indices = new int[n];
        for (int r = 0; r < nboot; r++) {
            if (draws == null) {
                for (int i = 0; i < n; i++) indices[i] = randomIndex(rng, n);
            } else {
                readIndices(draws, group, r+1, indices);
            }
            for (int j = 0; j < columns.length; j++) {
                stats[j][r] = mean(columns[j], indices);
                boot.printRecord(group, r+1, variables.get(j), stats[j][r]);
            }
        }
        for (int j = 0; j < columns.length; j++) {
            double estimate = mean(columns[j], null);
            var bounds = MatlabBootstrapIntervals.interval(columns[j], estimate, stats[j], alpha, type);
            if (!Double.isFinite(bounds.lower()) || !Double.isFinite(bounds.upper()))
                warnings.add("Undefined "+type+" interval for group "+group+", variable "+variables.get(j)
                            +". Inspect the observations and replicate means in bootstat.tsv.");
            ci.printRecord(group, variables.get(j), n, nboot, type, alpha, estimate,
                           number(bounds.lower()), number(bounds.upper()), number(bounds.bias()),
                           number(bounds.acceleration()));
        }
    }
    private static int randomIndex(MersenneTwister rng, int n) {
        long a = rng.nextInt() >>> 5;
        long b = rng.nextInt() >>> 6;
        return (int) ((a * 67108864.0 + b) / 9007199254740992.0 * n);
    }
    private static void readIndices(Iterator<CSVRecord> rows, String group, int replicate, int[] indices)
            throws IOException {
        if (!rows.hasNext()) throw new IOException("Missing bootstrap indices for "+group+", replicate "+replicate);
        var record = rows.next();
        if (!record.isConsistent() || !record.get("group").equals(group)
                || Integer.parseInt(record.get("replicate")) != replicate)
            throw new IOException("Expected indices for group "+group+", replicate "+replicate);
        String[] fields = record.get("indices").split(",", -1);
        if (fields.length != indices.length) throw new IOException("Supply one index per observation for "+group);
        for (int i = 0; i < indices.length; i++) {
            int index = Integer.parseInt(fields[i].strip());
            if (index < 1 || index > indices.length) throw new IOException("Bootstrap index outside 1.."+indices.length);
            indices[i] = index - 1;
        }
    }
    private static double mean(double[] values, int[] indices) throws IOException {
        double first = values[indices == null ? 0 : indices[0]];
        double sum = 0;
        boolean constant = true;
        for (int i = 0; i < values.length; i++) {
            double v = values[indices == null ? i : indices[i]];
            sum += v;
            if (v != first) constant = false;
        }
        if (constant) return first;
        if (!Double.isFinite(sum)) throw new IOException("The sum exceeds double precision. Rescale the input values.");
        return sum / values.length;
    }
    private static String number(double value) {
        return Double.isFinite(value) ? Double.toString(value) : "NA";
    }
}
