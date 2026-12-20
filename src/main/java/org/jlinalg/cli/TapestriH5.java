/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import io.jhdf.api.Dataset;
import io.jhdf.api.Group;
import io.jhdf.object.datatype.FixedPoint;
import io.jhdf.object.datatype.FloatingPoint;
import io.jhdf.object.datatype.StringData;
import io.jhdf.object.datatype.VariableLength;
import java.io.*;
import java.lang.reflect.Array;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Read one unmerged human Tapestri v2 run. No FASTQ or primary genotyper dependency. */
final class TapestriH5 {
    private TapestriH5() {}

    static int run(String mode, Map<String,String> opts, PrintStream out, PrintStream err) {
        return execute("clone-tracking",mode,Map.of("out",FollowupSupport.required(opts,"out")),out,err,
                (dir,meta,warnings) -> {
                    meta.put("options",opts);
                    warnings.add("Research QC only. Original Tapestri execution skipped. "
                            + "This v2 calculation does not call genotypes from sequence reads. "
                            + "The R006 release and patient-level inputs are unavailable.");
                    AnalysisFileSupport.Pin pin;
                    try {
                        pin = AnalysisFileSupport.input(opts,"input");
                    } catch (AccessDeniedException e) {
                        throw new Unavailable("Check HDF5 read permissions");
                    }
                    meta.put("input_sha256",pin.sha256());
                    try (var file = new HdfFile(pin.path())) {
                        boolean cells = mode.equals("tapestri-cells");
                        Group assay = group(group(file,"assays"),cells ? "dna_read_counts" : "dna_variants");
                        Group info = group(assay,"metadata");
                        String version = scalarText(info,"pipeline_version");
                        if (!version.matches("2\\.[0-9]+(?:\\.[0-9]+)?"))
                            throw new IOException("Only single-run v2 exports are supported. Found " + version);
                        meta.put("pipeline_version",version);
                        if (info.getChildren().containsKey("genome_version"))
                            meta.put("genome_version",scalarText(info,"genome_version"));
                        if (!version.equals("2.0.2"))
                            warnings.add("The complete control is v2.0.2. Check release, panel and subsetting for this file.");
                        var summary = new LinkedHashMap<String,Number>();
                        if (cells) {
                            if (!file.getChildren().containsKey("all_barcodes"))
                                throw new Unavailable("Restore the original H5 containing all_barcodes. Called cells alone cannot reproduce selection");
                            TapestriCells.call(group(group(file,"all_barcodes"),"dna_read_counts"),dir,summary,warnings);
                        } else TapestriVariants.filter(assay,dir,summary,warnings);
                        meta.put("summary",summary);
                        try (var report = output(dir,"summary.tsv","metric","value")) {
                            for (var e : summary.entrySet()) report.printRecord(e.getKey(),e.getValue());
                        }
                    }
                    pin.check();
                });
    }

    static Group group(Group parent, String name) throws IOException {
        if (parent.getChildren().get(name) instanceof Group g) return g;
        throw new IOException("Check HDF5 group " + parent.getPath() + "/" + name);
    }

    static Dataset dataset(Group parent, String name) throws IOException {
        if (parent.getChildren().get(name) instanceof Dataset d) return d;
        throw new IOException("Missing dataset " + parent.getPath() + "/" + name);
    }

    private static void text(Dataset d) throws IOException {
        if (!(d.getDataType() instanceof StringData || d.getDataType() instanceof VariableLength v
                && v.isVariableLengthString())) throw new IOException("Expected string values at " + d.getPath());
    }

    private static String scalarText(Group parent, String name) throws IOException {
        Dataset d = dataset(parent,name);
        text(d);
        if (d.getDimensions().length != 0 || !(d.getData() instanceof String value) || value.isBlank())
            throw new IOException("Use a single-run scalar " + name);
        return value;
    }

    static String[] ids(Group parent, String name, int n) throws IOException {
        Dataset d = dataset(parent,name);
        text(d);
        if (!Arrays.equals(d.getDimensions(),new int[]{n})) throw new IOException("Check length of " + d.getPath());
        if (name.equals("barcode") && parent.getChildren().containsKey("sample_name")) {
            Dataset names = dataset(parent,"sample_name");
            text(names);
            if (!Arrays.equals(names.getDimensions(),new int[]{n}))
                throw new IOException("Expected one sample name per barcode");
            String[] labels = (String[])names.getDataFlat();
            for (String s : labels)
                if (s == null || s.isBlank() || !s.equals(labels[0]))
                    throw new IOException("Supply an unmerged run with one nonblank sample name");
        }
        String[] values = (String[])d.getDataFlat();
        var seen = new HashSet<String>();
        for (String s : values) {
            if (s == null || s.isBlank() || s.equals("NA") || !s.equals(s.strip()) || !seen.add(s))
                throw new IOException("Use unique nonmissing identifiers at " + d.getPath());
            for (int i=0;i<s.length();i++)
                if (Character.isISOControl(s.charAt(i))) throw new IOException("Control character at " + d.getPath());
        }
        return values;
    }

    static int[] dimensions(Dataset d, int maxRows, int maxCols, long maxEntries) throws IOException {
        int[] a = d.getDimensions();
        if (a.length != 2 || a[0] < 1 || a[1] < 1 || a[0] > maxRows || a[1] > maxCols
                || (long)a[0]*a[1] > maxEntries)
            throw new IOException("Check dimensions and supported single-run size for " + d.getPath());
        return a;
    }

    static Dataset numeric(Group parent, String name, boolean allowReal, int... shape) throws IOException {
        Dataset d = dataset(parent,name);
        boolean supported = d.getDataType() instanceof FixedPoint t && (t.isSigned() || t.getSize()<8)
                || allowReal && d.getDataType() instanceof FloatingPoint f && (f.getSize()==4 || f.getSize()==8);
        if (!supported || !Arrays.equals(shape,d.getDimensions()))
            throw new IOException("Check numeric type and dimensions of " + d.getPath());
        return d;
    }

    static Object block(Dataset d, int row, int rows, int cols) {
        return d.getDataFlat(new long[]{row,0},new int[]{rows,cols});
    }

    static byte[] flags(Group parent, String name, int n) throws IOException {
        if (!parent.getChildren().containsKey(name)) return null;
        Object raw = numeric(parent,name,false,n).getDataFlat();
        byte[] flags = new byte[n];
        for (int i=0;i<n;i++) {
            long v = Array.getLong(raw,i);
            if (v!=0 && v!=1) throw new IOException("Expected binary values in " + name);
            flags[i]=(byte)v;
        }
        return flags;
    }

    static long integer(Object data, int i) {
        if (data instanceof long[] a) return a[i];
        if (data instanceof int[] a) return a[i];
        if (data instanceof short[] a) return a[i];
        if (data instanceof byte[] a) return a[i];
        return Array.getLong(data,i);
    }
}
