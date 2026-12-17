/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Reference fitting is dense. Targets are scored one row at a time with fixed reference scaling. */
final class PcaProjectionTables {
    private PcaProjectionTables() {}

    private static List<String> axes(int count) {
        var names=new ArrayList<String>();
        for (int i=1;i<=count;i++) names.add("PC"+i);
        return names;
    }

    private static String[] header(List<String> names,String... prefix) {
        var all=new ArrayList<>(List.of(prefix));
        all.addAll(names);
        return all.toArray(String[]::new);
    }

    private static Object[] record(double[] values,Object... prefix) {
        Object[] result=Arrays.copyOf(prefix,prefix.length+values.length);
        for (int j=0;j<values.length;j++) result[prefix.length+j]=values[j];
        return result;
    }

    private static String unique(CSVRecord row,String name,Set<String> seen) throws IOException {
        String id=field(row,name);
        if (!seen.add(id)) throw new IOException("Duplicate "+name+" at row "+row.getRecordNumber()+". Supply unique keys");
        return id;
    }

    private static List<String> columns(List<String> names,String... prefix) throws IOException {
        if (names.size()<=prefix.length || !names.subList(0,prefix.length).equals(List.of(prefix))
                || names.stream().anyMatch(String::isBlank))
            throw new IOException("Start with "+String.join(", ",prefix)+" then supply distinct named numeric columns");
        return List.copyOf(names.subList(prefix.length,names.size()));
    }

    private static double[] parse(CSVRecord row,int offset) throws IOException {
        double[] values=new double[row.size()-offset];
        for (int j=0;j<values.length;j++)
            values[j]=number(row.get(offset+j),"column "+(offset+j+1)+" at row "+row.getRecordNumber());
        return values;
    }

    static void fit(Path file,Path dir,int k,String scaling,Map<String,Object> meta) throws IOException {
        var rows=new ArrayList<double[]>();
        var ids=new LinkedHashSet<String>();
        List<String> features;
        try (var in=open(file,"id")) {
            features=columns(in.getHeaderNames(),"id");
            for (var row:in) {
                unique(row,"id",ids);
                rows.add(parse(row,1));
            }
        }
        var m=PcaReference.fit(rows.toArray(double[][]::new),k,scaling);
        var names=axes(k);
        try (var w=output(dir,"loadings.tsv",header(names,"feature","center","scale"));
             var d=output(dir,"spectrum.tsv","component","singular","proportion");
             var r=output(dir,"reference.tsv",header(names,"id"))) {
            for (int i=0;i<features.size();i++)
                w.printRecord(record(m.loadings()[i],features.get(i),m.center()[i],m.scale()[i]));
            for (int j=0;j<k;j++) {
                double s=m.singular()[j];
                d.printRecord(names.get(j),s,s*s/m.totalSS());
            }
            int i=0;
            for (String id:ids) r.printRecord(record(m.scores()[i++],id));
        }
        meta.put("scaling",scaling);
        meta.put("features",features.size());
        meta.put("input_rows",ids.size());
        meta.put("components",k);
        meta.put("total_ss",m.totalSS());
    }

    static double[] spectrum(Path file) throws IOException {
        List<Double> d=new ArrayList<>();
        try (var in=open(file,"component","singular")) {
            var h=in.getHeaderNames();
            if (!h.equals(List.of("component","singular")) && !h.equals(List.of("component","singular","proportion")))
                throw new IOException("Supply component and singular with optional proportion");
            double sum=0;
            for (var row:in) {
                if (!field(row,"component").equals("PC"+(d.size()+1)))
                    throw new IOException("Name components PC1, PC2, ... in order");
                d.add(number(field(row,"singular"),"singular"));
                if (h.size()==3) {
                    double p=number(field(row,"proportion"),"proportion");
                    sum+=p;
                    if (p<0 || sum>1+1e-10) throw new IOException("Check variance proportions");
                }
            }
        }
        double[] values=d.stream().mapToDouble(Double::doubleValue).toArray();
        OadpProjection.validate(values);
        return values;
    }

    private record Weight(double center,double scale,double[] coefficients) {}
    private record Model(List<String> names,Map<String,Weight> weights) {}

    private static Model read(Path file,double[] d) throws IOException {
        var weights=new LinkedHashMap<String,Weight>();
        try (var in=open(file,"feature","center","scale")) {
            var names=columns(in.getHeaderNames(),"feature","center","scale");
            if (names.contains("id") || names.contains("norm2"))
                throw new IOException("Rename weight columns id or norm2");
            if (d!=null && !names.equals(axes(d.length)))
                throw new IOException("Match loadings to the spectrum in order, starting with PC1");
            for (var row:in) {
                String key=field(row,"feature");
                double center=number(field(row,"center"),"center"), scale=number(field(row,"scale"),"scale");
                if (!(scale>0)) throw new IOException("Supply positive scale for "+key);
                if (weights.put(key,new Weight(center,scale,parse(row,3)))!=null)
                    throw new IOException("Remove duplicate feature "+key);
            }
            if (weights.isEmpty()) throw new IOException("Supply weights for at least one feature");
            if (d!=null) checkAxes(weights.values(),d.length);
            return new Model(names,weights);
        }
    }

    private static void checkAxes(Collection<Weight> weights,int k) throws IOException {
        if (k>weights.size()) throw new IOException("Supply at least as many features as components");
        for (int i=0;i<k;i++) for (int j=0;j<=i;j++) {
            double sum=0;
            for (var w:weights) sum+=w.coefficients[i]*w.coefficients[j];
            if (!(Math.abs(sum-(i==j ? 1 : 0))<=1e-10))
                throw new IOException("Use orthonormal loadings at full precision or choose product for arbitrary weights");
        }
    }

    // Compensated dot products of the scaled row with itself and each column of weights.
    private static void add(double[] sum,double[] correction,int j,double x) {
        double s=sum[j],next=s+x;
        correction[j]+=Math.abs(s)>=Math.abs(x) ? (s-next)+x : (x-next)+s;
        sum[j]=next;
    }

    private static double[] multiply(CSVRecord row,Model model,int[] positions) throws IOException {
        int k=model.names.size();
        double[] sum=new double[k+1],correction=new double[k+1];
        int i=0;
        for (var entry:model.weights.entrySet()) {
            var w=entry.getValue();
            double x=number(row.get(positions[i++]),entry.getKey());
            double z=(x-w.center)/w.scale;
            add(sum,correction,0,z*z);
            for (int j=0;j<k;j++) add(sum,correction,j+1,z*w.coefficients[j]);
        }
        for (int j=0;j<=k;j++) {
            sum[j]+=correction[j];
            if (!Double.isFinite(sum[j])) throw new IOException("Nonfinite projection. Rescale row "+row.getRecordNumber());
        }
        return sum;
    }

    static void project(Path file,Path dir,Path loadings,Path spec,Map<String,Object> meta,
                        List<String> warnings) throws IOException {
        double[] d=spec==null ? null : spectrum(spec);
        Model model=loadings==null ? null : read(loadings,d);
        var names=model==null ? axes(d.length) : model.names;
        var seen=new HashSet<String>();
        try (var in=open(file,"id");
             var scores=model==null ? null : output(dir,"scores.tsv",header(names,"id","norm2"));
             var oadp=d==null ? null : output(dir,"oadp.tsv",header(names,"id"));
             var diag=d==null ? null : output(dir,"diagnostics.tsv","id","rho","gap","condition_ratio")) {
            int[] positions=null;
            if (model==null) {
                if (!columns(in.getHeaderNames(),"id","norm2").equals(names))
                    throw new IOException("Match scores to the spectrum, starting with id, norm2, PC1");
            } else {
                var features=columns(in.getHeaderNames(),"id");
                if (!model.weights.keySet().equals(new HashSet<>(features)))
                    throw new IOException("Match the complete feature set in the target and loadings files");
                if (!features.equals(List.copyOf(model.weights.keySet())))
                    warnings.add("Reordered target features by name to match the weights. Confirm that their units also match.");
                var index=in.getHeaderMap();
                positions=model.weights.keySet().stream().mapToInt(index::get).toArray();
                meta.put("features",features.size());
            }
            for (var row:in) {
                String id=unique(row,"id",seen);
                try {
                    double[] values=model==null ? parse(row,1) : multiply(row,model,positions);
                    if (scores!=null) scores.printRecord(record(values,id));
                    if (d!=null) {
                        var r=OadpProjection.adjust(d,Arrays.copyOfRange(values,1,values.length),values[0]);
                        oadp.printRecord(record(r.coordinates(),id));
                        diag.printRecord(id,r.rho(),r.gap(),r.conditionRatio());
                    }
                } catch (IOException e) {
                    throw new IOException("Target row "+row.getRecordNumber()+". "+e.getMessage(),e);
                }
            }
        }
        if (seen.isEmpty()) throw new IOException("Supply at least one target row");
        meta.put("input_rows",seen.size());
        meta.put("outputs",names);
    }
}
