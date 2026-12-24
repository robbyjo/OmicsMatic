/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Batch correction of supplied embeddings using the harmonypy 0.0.10 profile. */
final class HarmonyJavaCli {
    private HarmonyJavaCli() {}
    private static final Set<String> KEYS = Set.of("method","engine","matrix","metadata","batch",
            "batch-columns","seed","theta","lambda","sigma","iterations","clusters","out");

    static int run(Map<String,String> o, PrintStream out, PrintStream err) {
        return VariantScoreAnalysis.execute("cell-embed","harmony",o,out,err,(dir,info,warnings) -> {
            for (var k : o.keySet())
                if (!KEYS.contains(k)) throw new IOException("Remove --" + k + " for Java Harmony");
            if (o.containsKey("batch") == o.containsKey("batch-columns"))
                throw new IOException("Supply either --batch or --batch-columns");
            var fields = o.containsKey("batch") ? List.of(o.get("batch"))
                    : Arrays.asList(o.get("batch-columns").split(",",-1));
            checkLabels(fields);
            if (fields.size() > 8 || fields.contains("obs_id"))
                throw new IOException("Use up to eight categorical columns other than obs_id");
            var matrix = PhmTables.input(o,"matrix");
            var metadata = PhmTables.input(o,"metadata");
            var pcs = readMatrix(matrix.path());
            int n = pcs.ids.size(), d = pcs.names.size();
            int clusters = o.containsKey("clusters") ? PhmTables.positive(o.get("clusters"),"clusters")
                    : Math.min(100,(int)Math.rint(n / 30.0));
            int steps = PhmTables.positive(o.getOrDefault("iterations","10"),"iterations");
            double sigma = PhmTables.number(o.getOrDefault("sigma","0.1"),"sigma");
            int seed;
            try { seed = Integer.parseInt(o.getOrDefault("seed","0")); }
            catch (NumberFormatException ex) { throw new IOException("Specify a nonnegative 32-bit integer seed"); }
            if (seed < 0 || sigma <= 0 || steps > 100)
                throw new IOException("Use a nonnegative seed, positive sigma and 1 to 100 iterations");
            if (clusters < 2 || clusters > Math.min(n,256) || (long)n * clusters > 10000000L)
                throw new IOException("Choose --clusters between 2 and min(256, cells), at most ten million memberships");
            var design = design(metadata.path(),pcs.ids,fields);
            double[] theta = expand(o,"theta",design.sizes);
            double[] lambda = expand(o,"lambda",design.sizes);
            long work = (long)n * clusters * d * (250L + 40L * steps)
                    + (long)steps * clusters * theta.length * theta.length * theta.length;
            if (work > 40000000000L)
                throw new IOException("Fit exceeds the numerical work limit. Review clusters, dimensions and iterations or use the original workflow");
            info.put("engine","java");
            info.put("profile","harmonypy 0.0.10 with scikit-learn 1.3.2 initialization");
            info.put("matrix_sha256",matrix.sha256());
            info.put("metadata_sha256",metadata.sha256());
            info.put("cells",n);
            info.put("components",d);
            info.put("batch_columns",fields);
            info.put("category_counts",Arrays.stream(design.sizes).boxed().toList());
            info.put("clusters",clusters);
            info.put("seed",seed);
            info.put("sigma",sigma);
            info.put("theta",o.getOrDefault("theta","1"));
            info.put("lambda",o.getOrDefault("lambda","1"));
            info.put("max_iterations",steps);
            HarmonyFit.Result fit = HarmonyFit.fit(pcs.data,design.ids,theta,lambda,clusters,seed,steps,sigma);
            if (!fit.converged()) warnings.add("WARNING. Harmony reached its iteration limit before convergence. "
                    + "Check objective.tsv and consider increasing --iterations before using these coordinates.");
            else if (fit.objective()[fit.rounds().length] > fit.objective()[fit.rounds().length-1])
                warnings.add("WARNING. The signed harmonypy stopping rule ended on an objective increase. "
                        + "Review objective.tsv, parameter sensitivity and biological covariates.");
            info.put("iterations",fit.rounds().length);
            info.put("converged",fit.converged());
            write(dir,"results.tsv",pcs.ids,pcs.names,fit.corrected());
            List<String> labels = new ArrayList<>();
            for (int i=1; i<=clusters; i++) labels.add("cluster"+i);
            write(dir,"memberships.tsv",pcs.ids,labels,fit.memberships());
            try (var table = output(dir,"objective.tsv","iteration","objective","kmeans_round")) {
                for (int i=0; i<fit.objective().length; i++)
                    table.printRecord(i,fit.objective()[i],i==0 ? "NA" : fit.rounds()[i-1]);
            }
            matrix.check();
            metadata.check();
        });
    }

    private record Matrix(List<String> ids,List<String> names,double[][] data) {}
    private record Design(int[][] ids,int[] sizes) {}

    private static void label(String name) throws IOException {
        if (name.isBlank() || !name.equals(name.strip()) || name.indexOf('\uFFFD')>=0
                || name.chars().anyMatch(Character::isISOControl))
            throw new IOException("Use nonblank labels without surrounding whitespace or control characters");
    }
    private static void checkLabels(List<String> names) throws IOException {
        for (String s : names) label(s);
        if (new HashSet<>(names).size()!=names.size()) throw new IOException("Supply unique column names");
    }

    private static CSVParser open(Path path) throws IOException {
        if (Files.size(path)>256L*1024*1024) throw new IOException("Use inputs no larger than 256 MiB each");
        return CSVFormat.DEFAULT.builder().setDelimiter('\t').setIgnoreEmptyLines(false).get()
                .parse(FollowupSupport.textReader(path));
    }
    private static List<String> header(Iterator<CSVRecord> rows) throws IOException {
        if (!rows.hasNext()) throw new IOException("Supply a nonempty TSV table");
        List<String> names = rows.next().toList();
        checkLabels(names);
        if (names.size()<2 || !names.get(0).equals("obs_id"))
            throw new IOException("Use obs_id first followed by named data columns");
        return names;
    }

    private static Matrix readMatrix(Path path) throws IOException {
        try (var table = open(path)) {
            var it = table.iterator();
            var names = header(it);
            int d = names.size()-1;
            if (d < 2 || d > 256) throw new IOException("Supply 2 to 256 embedding coordinates per cell");
            var ids = new ArrayList<String>();
            var data = new ArrayList<double[]>();
            var seen = new HashSet<String>();
            while (it.hasNext()) {
                var row = it.next();
                if (row.size()!=d+1) throw new IOException("Check matrix width at row "+row.getRecordNumber());
                label(row.get(0));
                if (!seen.add(row.get(0))) throw new IOException("Duplicate obs_id in embedding");
                if (seen.size()>250000 || (long)seen.size()*d>10000000L)
                    throw new IOException("Maximum 250,000 cells or ten million input coordinates");
                double[] v = new double[d];
                for (int j=0; j<d; j++) v[j]=PhmTables.number(row.get(j+1),names.get(j+1));
                ids.add(row.get(0));
                data.add(v);
            }
            if (ids.size()<4) throw new IOException("Supply at least four cells");
            return new Matrix(ids,names.subList(1,names.size()),data.toArray(double[][]::new));
        }
    }

    private static Design design(Path path,List<String> ids,List<String> fields) throws IOException {
        var index = new HashMap<String,Integer>();
        for (int i=0; i<ids.size(); i++) index.put(ids.get(i),i);
        int[][] codes = new int[ids.size()][fields.size()];
        int[] sizes = new int[fields.size()];
        List<Map<String,Integer>> levels = new ArrayList<>();
        try (var table = open(path)) {
            var it = table.iterator();
            var names = header(it);
            int[] columns = fields.stream().mapToInt(names::indexOf).toArray();
            for (int col : columns) {
                if (col<1) throw new IOException("Missing requested batch column in metadata");
                levels.add(new LinkedHashMap<>());
            }
            while (it.hasNext()) {
                var row = it.next();
                if (row.size()!=names.size()) throw new IOException("Check metadata width at row "+row.getRecordNumber());
                Integer i = index.remove(row.get(0));
                if (i==null) throw new IOException("Duplicate or unexpected metadata obs_id at row "+row.getRecordNumber());
                for (int j=0; j<columns.length; j++) {
                    String value=row.get(columns[j]);
                    label(value);
                    var map=levels.get(j);
                    codes[i][j]=map.computeIfAbsent(value,key -> map.size());
                    if (map.size()>256) throw new IOException("At most 256 total batch levels");
                }
            }
        }
        if (!index.isEmpty()) throw new IOException("Supply metadata for every embedding obs_id");
        int count=0;
        for (int j=0; j<fields.size(); j++) {
            var map=levels.get(j);
            if (map.size()<2) throw new IOException("Supply at least two categories for "+fields.get(j));
            sizes[j]=map.size();
            int[] sorted=new int[map.size()];
            for (String s : new TreeSet<>(map.keySet())) sorted[map.get(s)]=count++;
            for (var row : codes) row[j]=sorted[row[j]];
        }
        if (count>256) throw new IOException("At most 256 total batch levels");
        return new Design(codes,sizes);
    }

    private static double[] expand(Map<String,String> o,String key,int[] sizes) throws IOException {
        String[] values=o.getOrDefault(key,"1").split(",",-1);
        if (values.length!=1 && values.length!=sizes.length)
            throw new IOException("Use one --"+key+" value or one per batch column");
        double[] result=new double[Arrays.stream(sizes).sum()];
        int pos=0;
        for (int j=0; j<sizes.length; j++) {
            double v=PhmTables.number(values.length==1 ? values[0] : values[j],key);
            if (v<0 || (key.equals("lambda") && v==0))
                throw new IOException("Use nonnegative theta and strictly positive lambda");
            Arrays.fill(result,pos,pos+sizes[j],v);
            pos+=sizes[j];
        }
        return result;
    }

    private static void write(Path dir,String file,List<String> ids,List<String> names,double[][] values) throws IOException {
        String[] headers=new String[names.size()+1];
        headers[0]="obs_id";
        for (int j=0; j<names.size(); j++) headers[j+1]=names.get(j);
        try (var table=output(dir,file,headers)) {
            Object[] row=new Object[headers.length];
            for (int i=0; i<ids.size(); i++) {
                row[0]=ids.get(i);
                for (int j=0; j<names.size(); j++) {
                    double v=values[i][j];
                    if (!Double.isFinite(v)) throw new IOException("Nonfinite "+file+" coordinate. Inspect the supplied embedding");
                    row[j+1]=v;
                }
                table.printRecord(row);
            }
        }
    }
}
