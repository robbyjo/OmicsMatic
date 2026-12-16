/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.BitSet;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.TreeSet;
import java.util.regex.Pattern;

/** GENIE matrix construction from the R017 notebook and its recorded SelectSim 0.0.1.3. */
final class OncoKbSelectSim {
    private OncoKbSelectSim() {}

    private static Map<String,Integer> columnIndices(String line,String... required) throws IOException {
        if (line==null) throw new IOException("Empty input table");
        String[] fields=line.split("\t",-1);
        var positions=new HashMap<String,Integer>();
        for (int i=0;i<fields.length;i++)
            if (fields[i].isEmpty() || positions.put(fields[i],i)!=null)
                throw new IOException("Blank or duplicate table header");
        if (!positions.keySet().containsAll(List.of(required)))
            throw new IOException("Required columns: "+String.join(", ",required));
        return positions;
    }
    static final Set<String> OPTIONS = Set.of("maf", "samples", "panels", "genes", "catalogue", "out");
    private static final Set<String> IGNORE = Set.of("Silent","Intron","RNA","3'UTR","5'UTR","5'Flank","3'Flank","IGR");
    private static final Set<String> TRUNCATING = Set.of("Frame_Shift_Del","Frame_Shift_Ins","In_Frame_Del",
            "In_Frame_Ins","Nonsense_Mutation","Nonstop_Mutation","Splice_Region","Splice_Site","Translation_Start_Site");
    private static final Pattern TERMINAL_CAPITALS = Pattern.compile("[A-Z]+$");

    private record Panel(String center, String assay) {}
    private record Mutation(String gene, String position) {}
    private static final class Sample {
        final BitSet hotspot = new BitSet();
        final BitSet truncating = new BitSet();
        boolean anyHotspot;
        long missenseRows, truncatingRows;
    }

    @FunctionalInterface
    private interface Row {
        void accept(String[] fields) throws IOException;
    }

    /** Stream only the required columns, in their requested order, from each TSV. */
    private static void rows(Map<String,String> options, String key, Map<String,Object> manifest,
                             Row fn, String... columns) throws IOException {
        String file = options.get(key);
        if (file == null || file.isBlank() || !Files.isRegularFile(Path.of(file)))
            throw new VariantScoreAnalysis.Unavailable("Supply your authorized --" + key + " TSV input");
        Path path = Path.of(file);
        manifest.put(key + "_sha256", FollowupSupport.hash(path));
        try (var reader = FollowupSupport.textReader(path)) {
            String line = reader.readLine();
            while (line != null && line.startsWith("#")) line = reader.readLine();
            if (line == null) throw new IOException("Missing TSV header in --" + key);
            var header = columnIndices(line, columns);
            int width = line.split("\\t", -1).length;
            int[] selected = new int[columns.length];
            for (int i=0; i<selected.length; i++) selected[i] = header.get(columns[i]);
            long record = 0;
            while ((line = reader.readLine()) != null) {
                record++;
                String[] values = line.split("\\t", -1);
                if (values.length != width)
                    throw new IOException("Unexpected field count in --" + key + " data row " + record);
                String[] fields = new String[selected.length];
                for (int i=0; i<selected.length; i++) fields[i] = values[selected[i]];
                fn.accept(fields);
            }
        }
    }

    private static String label(String value, String input) throws IOException {
        if (value.isBlank() || value.equals("NA")) throw new IOException("Missing identifier in --" + input);
        return value;
    }

    /** R substr(protein,3,1000), then gsub('[A-Z]*$', '', ...); no HGVS parsing. */
    static String position(String protein) {
        int n = protein.codePointCount(0,protein.length());
        if (n < 3) return "";
        String cropped = protein.substring(protein.offsetByCodePoints(0,2),
                protein.offsetByCodePoints(0,Math.min(n,1000)));
        return TERMINAL_CAPITALS.matcher(cropped).replaceFirst("");
    }

    static void run(Map<String,String> options, Path out, Map<String,Object> manifest, List<String> warnings)
            throws Exception {
        var genes = new LinkedHashMap<String,Integer>();
        rows(options,"genes",manifest,f -> genes.computeIfAbsent(label(f[0],"genes"), g -> genes.size()),"gene");
        if (genes.isEmpty()) throw new IOException("The considered gene roster is empty");
        var catalogue = new HashSet<Mutation>();
        rows(options,"catalogue",manifest,f -> catalogue.add(new Mutation(label(f[0],"catalogue"),label(f[1],"catalogue"))),
                "gene","mut");
        var metadata = new LinkedHashMap<String,Panel>();
        var panels = new TreeSet<>(Comparator.comparing(Panel::center).thenComparing(Panel::assay));
        rows(options,"samples",manifest,f -> {
            String id = label(f[0],"samples");
            Panel panel = new Panel(label(f[1],"samples"),label(f[2],"samples"));
            Panel previous = metadata.putIfAbsent(id,panel);
            if (previous != null && !previous.equals(panel))
                throw new IOException("A sample has conflicting center or assay assignments");
            panels.add(panel);
        },"SAMPLE_ID","CENTER","SEQ_ASSAY_ID");
        if (metadata.isEmpty()) throw new IOException("The sample metadata have no rows");
        var panelGenes = new HashMap<String,Set<String>>();
        rows(options,"panels",manifest,f -> panelGenes.computeIfAbsent(label(f[0],"panels"),
                k -> new HashSet<>()).add(label(f[1],"panels")),"SEQ_ASSAY_ID","Hugo_Symbol");
        for (Panel p : panels) if (!panelGenes.containsKey(p.assay))
            throw new IOException("No panel gene roster supplied for assay " + p.assay);
        var samples = new LinkedHashMap<String,Sample>();
        var unmatchedMafSamples = new HashSet<String>();
        var unmatchedMafRows = new java.util.concurrent.atomic.AtomicLong();
        rows(options,"maf",manifest,f -> {
            if (!metadata.containsKey(f[0])) {
                unmatchedMafSamples.add(f[0]);
                unmatchedMafRows.incrementAndGet();
                return;
            }
            Sample s = samples.computeIfAbsent(f[0],k -> new Sample());
            Integer gene = genes.get(f[1]);
            if (f[2].equals("Missense_Mutation")) s.missenseRows++;
            if (TRUNCATING.contains(f[2])) {
                s.truncatingRows++;
                if (gene != null) s.truncating.set(gene);
            }
            if (!IGNORE.contains(f[2]) && catalogue.contains(new Mutation(f[1],position(f[3])))) {
                s.anyHotspot = true;
                if (gene != null) s.hotspot.set(gene);
            }
        },"Tumor_Sample_Barcode","Hugo_Symbol","Variant_Classification","HGVSp_Short");
        // The panel loop uses the missense matrix's row order for BOTH output matrices.
        var byAssay = new HashMap<String,List<String>>();
        for (boolean positive : List.of(true,false)) {
            for (var e : samples.entrySet()) if (e.getValue().anyHotspot == positive)
                byAssay.computeIfAbsent(metadata.get(e.getKey()).assay,k -> new ArrayList<>()).add(e.getKey());
        }
        try (var summary = VariantScoreAnalysis.output(out,"panels.tsv","center","panel","directory","samples",
                     "genes","missense_positives","truncating_positives")) {
            int index = 0;
            for (Panel p : panels) {
                String dir = String.format(Locale.ROOT,"panel-%03d",++index);
                List<String> ids = byAssay.getOrDefault(p.assay,List.of());
                List<String> columns = genes.keySet().stream().filter(panelGenes.get(p.assay)::contains).toList();
                Path folder = Files.createDirectory(out.resolve(dir));
                long hits = matrix(folder,"missense.tsv",ids,columns,genes,samples,true);
                long trunc = matrix(folder,"truncating.tsv",ids,columns,genes,samples,false);
                summary.printRecord(p.center,p.assay,dir,ids.size(),columns.size(),hits,trunc);
            }
        }
        try (var tmb=VariantScoreAnalysis.output(out,"tmb.tsv","sample","missense_rows","truncating_rows");
             var excluded=VariantScoreAnalysis.output(out,"excluded-samples.tsv","sample","reason")) {
            for (var e : samples.entrySet())
                tmb.printRecord(e.getKey(),e.getValue().missenseRows,e.getValue().truncatingRows);
            for (String id : metadata.keySet()) if (!samples.containsKey(id)) excluded.printRecord(id,"NO_MAF_ROW");
        }
        manifest.put("maf_rows_without_metadata",unmatchedMafRows.get());
        manifest.put("maf_samples_without_metadata",unmatchedMafSamples.size());
        if (!unmatchedMafSamples.isEmpty())
            warnings.add("Excluded " + unmatchedMafRows + " MAF rows from " + unmatchedMafSamples.size()
                    + " samples without matching sample metadata.");
        manifest.put("metadata_samples",metadata.size());
        manifest.put("samples_with_maf_records",samples.size());
        manifest.put("considered_genes",genes.size());
        manifest.put("unique_lookup_keys",catalogue.size());
        manifest.put("panel_groups",panels.size());
        manifest.put("study_notebook_commit","168408533045a13ca96155f0a524bbccb1a06a63");
        manifest.put("selectsim_version","0.0.1.3");
        manifest.put("historical_catalogue_documentation","OncoKB v3.9; identity of supplied lookup is user-defined");
        manifest.put("keying","gene and normalized protein position; separate consequence-based truncating matrix");
    }

    private static long matrix(Path folder,String name,List<String> ids,List<String> columns,Map<String,Integer> genes,
                               Map<String,Sample> samples,boolean hotspot) throws IOException {
        String[] header = new String[columns.size()+1];
        header[0] = "sample";
        int[] indices = new int[columns.size()];
        for (int i=0; i<columns.size(); i++) {
            header[i+1] = columns.get(i);
            indices[i] = genes.get(columns.get(i));
        }
        long positives = 0;
        try (var w = VariantScoreAnalysis.output(folder,name,header)) {
            Object[] fields = new Object[header.length];
            for (String id : ids) {
                fields[0] = id;
                BitSet bits = hotspot ? samples.get(id).hotspot : samples.get(id).truncating;
                for (int i=0; i<indices.length; i++) {
                    boolean positive = bits.get(indices[i]);
                    fields[i+1] = positive ? "1" : "0";
                    if (positive) positives++;
                }
                w.printRecord(fields);
            }
        }
        return positives;
    }
}
