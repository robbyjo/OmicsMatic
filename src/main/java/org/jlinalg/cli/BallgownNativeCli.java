/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.BallgownTables.*;

public final class BallgownNativeCli {
    private BallgownNativeCli() {}

    public static final String HELP = """
        ballgown expression --samples samples.tsv [--feature transcript|gene|exon|intron] [--measure NAME] --out NEW
        Manifest headers are sample and directory. Relative paths start at the manifest directory.
        Transcript measures: FPKM (default), cov. Gene: FPKM, using e_data.ctab and e2t.ctab.
        Exon: rcount (default), ucount, mrcount, cov, cov_sd, mcov, mcov_sd. Intron: rcount, ucount, mrcount.
        Outputs expression.tsv and features.tsv in numeric feature ID order, or C-collated gene ID order.
        Gene mode also reports the linked exon widths used for every transcript in transcript-lengths.tsv.
        """;

    public static int run(String op,String[] args,PrintStream out,PrintStream err) {
        if (Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        if (!"expression".equals(op)) {
            err.println("Unknown native Ballgown operation. See ballgown expression --help.");
            return 2;
        }
        try {
            var options=FollowupSupport.options(args,Set.of("samples","feature","measure","out"));
            return VariantScoreAnalysis.execute("ballgown",op,options,out,err,(dir,manifest,warnings) -> {
                String feature=options.getOrDefault("feature","transcript");
                String defaultMeasure;
                List<String> schema;
                String file;
                List<String> measures;
                switch (feature) {
                    case "transcript","gene" -> {
                        defaultMeasure="FPKM"; schema=TRANSCRIPT; file="t_data.ctab";
                        measures=feature.equals("gene") ? List.of("FPKM") : List.of("cov","FPKM");
                    }
                    case "exon" -> {
                        defaultMeasure="rcount"; schema=EXON; file="e_data.ctab"; measures=EXON.subList(5,EXON.size());
                    }
                    case "intron" -> {
                        defaultMeasure="rcount"; schema=INTRON_FIELDS; file="i_data.ctab"; measures=INTRON_FIELDS.subList(5,INTRON_FIELDS.size());
                    }
                    default -> throw new IOException("Use transcript, gene, exon or intron for --feature");
                }
                String measure=options.getOrDefault("measure",defaultMeasure);
                if (!measures.contains(measure)) throw new IOException("Supported scalar " + feature + " measurements: "+measures);
                Path source=Path.of(FollowupSupport.required(options,"samples"));
                List<BallgownInputs.Sample> samples=BallgownInputs.samples(source);
                manifest.put("sample_manifest_sha256",FollowupSupport.hash(source));
                extract(dir,samples,feature,measure,schema,file,manifest,warnings);
            });
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See ballgown expression --help.");
            return 2;
        }
    }

    private static void extract(Path dir,List<BallgownInputs.Sample> samples,String feature,String measure,
                                List<String> schema,String file,Map<String,Object> manifest,List<String> warnings)
            throws Exception {
        boolean gene=feature.equals("gene");
        boolean transcripts=gene || feature.equals("transcript");
        List<String> header=new ArrayList<>(List.of("feature_id"));
        NavigableMap<Integer,Feature> features=new TreeMap<>();
        Map<Integer,double[]> values=new HashMap<>();
        Map<String,Map<String,String>> hashes=new LinkedHashMap<>();
        BallgownGenes.Geometry firstGeometry=null;
        int measurementIndex=schema.indexOf(measure);
        long[] nonfinite={0};
        for (int sampleIndex=0;sampleIndex<samples.size();sampleIndex++) {
            int column=sampleIndex;
            var sample=samples.get(column);
            if (sample.id().equals("feature_id")) throw new IOException("Sample label feature_id collides with the matrix header");
            header.add(sample.id());
            Map<String,String> sampleHashes=new LinkedHashMap<>();
            hashes.put(sample.id(),sampleHashes);
            Set<Integer> seen=new HashSet<>();
            read(sample.directory().resolve(file),schema,sampleHashes,row -> {
                Feature current=feature(row,transcripts);
                if (!seen.add(current.id())) throw new IOException("Duplicate " + feature + " ID " + current.id());
                if (column==0) {
                    features.put(current.id(),current);
                    values.put(current.id(),new double[samples.size()]);
                } else {
                    Feature first=features.get(current.id());
                    if (first==null || !current.matches(first))
                        throw new IOException("Feature ID " + current.id() + " differs from the first sample's assembly; use one shared annotation");
                }
                double value=measurement(row[measurementIndex],measure);
                if (!Double.isFinite(value)) nonfinite[0]++;
                values.get(current.id())[column]=value;
            });
            if (seen.size()!=features.size())
                throw new IOException("Sample " + sample.id() + " lacks " + (features.size()-seen.size()) + " features present in the first sample");
            if (gene) {
                var geometry=BallgownGenes.geometry(sample.directory(),sampleHashes,features);
                if (column==0) firstGeometry=geometry;
                else if (!geometry.equals(firstGeometry))
                    throw new IOException("Linked exon coordinates or e2t topology differ in sample " + sample.id()
                            + "; quantify all samples against one shared transcript assembly");
            }
        }
        int outputRows;
        if (gene) {
            outputRows=BallgownGenes.write(dir,header,features,values,firstGeometry,manifest,warnings);
        } else {
            writeFeatures(dir,features,transcripts);
            try (var matrix=VariantScoreAnalysis.output(dir,"expression.tsv",header.toArray(String[]::new))) {
                for (Feature f:features.values()) {
                    double[] signal=values.get(f.id());
                    Object[] line=new Object[signal.length+1];
                    line[0]=f.id();
                    for (int j=0;j<signal.length;j++) line[j+1]=render(signal[j]);
                    matrix.printRecord(line);
                }
            }
            outputRows=features.size();
        }
        manifest.put("source_table_sha256",hashes);
        manifest.put("feature",feature);
        manifest.put("measure",measure);
        manifest.put("samples",samples.size());
        manifest.put("input_feature_rows",features.size());
        manifest.put("matrix_rows",outputRows);
        manifest.put("nonfinite_input_measurements",nonfinite[0]);
        if (nonfinite[0]>0) warnings.add(nonfinite[0]+" input measurements were missing or nonfinite. Missing transcript values propagate to gene FPKM.");
        if (outputRows==0) warnings.add("No "+feature+" rows were present; the expression matrix contains its header only.");
    }

    private static void writeFeatures(Path dir,Map<Integer,Feature> features,boolean transcripts) throws Exception {
        List<String> header=new ArrayList<>(List.of("feature_id","chr","strand","start","end"));
        if (transcripts) header.addAll(List.of("t_name","num_exons","length","gene_id","gene_name"));
        try (var output=VariantScoreAnalysis.output(dir,"features.tsv",header.toArray(String[]::new))) {
            for (Feature f:features.values()) {
                Span span=f.span();
                List<Object> line=new ArrayList<>(List.of(f.id(),span.chr(),span.strand(),span.start(),span.end()));
                if (transcripts) line.addAll(List.of(f.name(),f.exonCount(),f.length(),f.gene(),f.symbol()));
                output.printRecord(line.toArray());
            }
        }
    }
}
