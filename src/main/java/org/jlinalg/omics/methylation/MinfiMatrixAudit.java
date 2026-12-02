/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.omics.methylation;

import java.io.BufferedInputStream;
import java.io.DataInputStream;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;

/** Complete exported assay validation; normalization fits remain original minfi operations. */
public final class MinfiMatrixAudit {
    private MinfiMatrixAudit() { }
    private static void require(boolean condition, String message) throws IOException {
        if (!condition) throw new IOException(message);
    }
    private record Matrix(Path root, List<String> rows, List<String> columns, long cells) {
        static Matrix open(Path root) throws IOException {
            require(Files.isDirectory(root, LinkOption.NOFOLLOW_LINKS), "Missing regular assay directory: " + root);
            List<String> rows = axis(root.resolve("rows.txt"));
            List<String> columns = axis(root.resolve("columns.txt"));
            long cells = Math.multiplyExact((long) rows.size(), columns.size());
            Path data = root.resolve("values.f64le");
            require(Files.isRegularFile(data, LinkOption.NOFOLLOW_LINKS) && !Files.isSymbolicLink(data)
                && Files.size(data) == Math.multiplyExact(cells, 8), "Incomplete assay payload: " + root);
            return new Matrix(root, rows, columns, cells);
        }
        DataInputStream stream() throws IOException {
            return new DataInputStream(new BufferedInputStream(Files.newInputStream(root.resolve("values.f64le")), 262144));
        }
    }
    private static List<String> axis(Path path) throws IOException {
        require(Files.isRegularFile(path, LinkOption.NOFOLLOW_LINKS) && !Files.isSymbolicLink(path)
            && Files.size(path) <= 128L * 1024 * 1024, "Invalid/oversized axis: " + path);
        List<String> values = Files.readAllLines(path, StandardCharsets.UTF_8);
        require(!values.isEmpty() && values.size() == new HashSet<>(values).size(), "Empty/duplicated assay axis: " + path);
        for (String value : values) require(!value.isEmpty() && value.indexOf('\t') < 0
            && value.indexOf('\r') < 0 && value.indexOf('\u0000') < 0, "Invalid literal axis token: " + path);
        return List.copyOf(values);
    }
    private static MinfiValues.Value next(DataInputStream stream) throws IOException {
        long bits = Long.reverseBytes(stream.readLong());
        double value = Double.longBitsToDouble(bits);
        // R_IsNA identifies the low payload word 1954, including quieted NA.
        return Double.isNaN(value) && (bits & 0xffffffffL) == 1954L
            ? MinfiValues.Value.missing() : MinfiValues.Value.of(value);
    }
    private static double compare(MinfiValues.Value actual, MinfiValues.Value expected, String label, long cell) throws IOException {
        require(actual.na() == expected.na(), "NA marker differs in " + label + " at cell " + cell);
        double a = actual.number(), e = expected.number();
        if (Double.isNaN(e)) {require(Double.isNaN(a), "NaN marker differs in " + label + " at " + cell); return 0;}
        if (!Double.isFinite(e)) {require(a == e, "Infinity differs in " + label + " at " + cell); return 0;}
        double error = Math.abs(a-e);
        require(Double.isFinite(a) && error <= 2e-11 * Math.max(1, Math.abs(e)), "Derived value differs in " + label + " at " + cell + ": " + a + " versus " + e);
        return error;
    }
    /** Scans every exported cell and checks all available MethylSet accessor values. */
    public static String audit(Path output) throws IOException {
        Path assays = output.resolve("assays");
        var expectedSamples = new ArrayList<String>();
        List<String> sampleLines = Files.readAllLines(output.resolve("samples.tsv"), StandardCharsets.UTF_8);
        require(!sampleLines.isEmpty() && sampleLines.get(0).equals("sample_id\tbasename"), "Invalid captured sample header");
        for (int i=1;i<sampleLines.size();i++) {
            String[] fields = sampleLines.get(i).split("\t", -1); require(fields.length == 2, "Invalid captured sample row"); expectedSamples.add(fields[0]);
        }
        List<Matrix> all = new ArrayList<>();
        try (var directories = Files.list(assays)) {
            for (Path path : directories.sorted().toList()) {
                Matrix matrix = Matrix.open(path); require(matrix.columns().equals(expectedSamples), "Complete sample order differs: " + path); all.add(matrix);
            }
        }
        require(all.size() == 8 || all.size() == 10, "Unexpected complete assay set");
        List<String> names = all.stream().map(m -> m.root().getFileName().toString()).toList();
        var required = new HashSet<>(List.of("raw-red","raw-green","raw-meth","raw-unmeth","detection-p","beta","m-value","copy-number"));
        String profile = Files.readString(output.resolve("PROFILE.txt"), StandardCharsets.US_ASCII).trim();
        require(List.of("raw","noob","illumina","quantile","funnorm","noob-quantile").contains(profile), "Unknown original profile");
        boolean methyl = List.of("raw","noob","illumina").contains(profile);
        require(Files.exists(assays.resolve("meth")) == methyl && Files.exists(assays.resolve("unmeth")) == methyl,
            "Original profile requires its complete assay types; never omit native checks by removing Meth/Unmeth");
        if (methyl) required.addAll(List.of("meth","unmeth"));
        require(new HashSet<>(names).equals(required), "Complete assay names differ");
        Matrix beta = Matrix.open(assays.resolve("beta"));
        for (String name : List.of("m-value","copy-number")) {
            Matrix matrix = Matrix.open(assays.resolve(name)); require(matrix.rows().equals(beta.rows()), "Normalized probe order differs: " + name);
        }
        Matrix red = Matrix.open(assays.resolve("raw-red")), green = Matrix.open(assays.resolve("raw-green"));
        Matrix rawMeth = Matrix.open(assays.resolve("raw-meth")), rawUnmeth = Matrix.open(assays.resolve("raw-unmeth"));
        Matrix detection = Matrix.open(assays.resolve("detection-p"));
        require(red.rows().equals(green.rows()) && rawMeth.rows().equals(rawUnmeth.rows()), "Raw channel/intensity probe order differs");
        var rawIds = new HashSet<>(rawMeth.rows());
        require(rawIds.equals(new HashSet<>(detection.rows())) && rawIds.containsAll(beta.rows()), "Detection/normalized probes escape complete raw probes");
        var perAssay = new StringBuilder("{");
        long scanned = 0, na = 0, nan = 0, inf = 0;
        for (Matrix matrix : all) {
            String name = matrix.root().getFileName().toString();
            boolean originalMean = name.equals("raw-red") || name.equals("raw-green");
            long ownNA = 0, ownNaN = 0, ownPositive = 0, ownNegative = 0;
            try (var stream = matrix.stream()) {
                for (long i=0;i<matrix.cells();i++) {
                    var value = next(stream); scanned++;
                    if (value.na()) {na++; ownNA++;} else if (Double.isNaN(value.number())) {nan++; ownNaN++;}
                    else if (Double.isInfinite(value.number())) {inf++; if (value.number() > 0) ownPositive++; else ownNegative++;}
                    if (originalMean)
                        require(!value.na() && Double.isFinite(value.number()) && value.number() >= 0 && value.number() <= 65535 && value.number() == Math.rint(value.number()), "Invalid original unsigned IDAT mean");
                }
                require(stream.read() == -1, "Extra assay values");
            }
            if (perAssay.length() > 1) perAssay.append(',');
            perAssay.append('"').append(matrix.root().getFileName()).append("\":{\"rows\":").append(matrix.rows().size())
                .append(",\"columns\":").append(matrix.columns().size()).append(",\"NA_count\":").append(ownNA)
                .append(",\"NaN_count\":").append(ownNaN).append(",\"positive_infinity_count\":").append(ownPositive)
                .append(",\"negative_infinity_count\":").append(ownNegative).append('}');
        }
        perAssay.append('}');
        long comparisons = 0; double maximumError = 0;
        if (methyl) {
            Matrix meth = Matrix.open(assays.resolve("meth")), unmeth = Matrix.open(assays.resolve("unmeth"));
            require(meth.rows().equals(beta.rows()) && unmeth.rows().equals(beta.rows()), "MethylSet probe order differs");
            try (var ms=meth.stream();var us=unmeth.stream();var bs=beta.stream();
                 var vs=Matrix.open(assays.resolve("m-value")).stream();var cs=Matrix.open(assays.resolve("copy-number")).stream()) {
                for(long i=0;i<beta.cells();i++) {
                    var m=next(ms);var u=next(us);
                    maximumError=Math.max(maximumError,compare(next(bs),MinfiValues.beta(m,u,MinfiValues.BetaOptions.defaults()),"beta",i));
                    maximumError=Math.max(maximumError,compare(next(vs),MinfiValues.methylM(m,u),"M",i));
                    maximumError=Math.max(maximumError,compare(next(cs),MinfiValues.copyNumber(m,u),"CN",i));
                    comparisons+=3;
                }
            }
        }
        else {
            // Original quantile stores only M; original funnorm stores only Beta
            // (Illumina-offset conversion). Preserve that source assay precedence.
            try (var bs=beta.stream();var ms=Matrix.open(assays.resolve("m-value")).stream()) {
                for(long i=0;i<beta.cells();i++) {
                    var b=next(bs);var m=next(ms);
                    maximumError=Math.max(maximumError,profile.equals("funnorm")
                        ?compare(m,MinfiValues.logit2(b),"RatioSet M from stored Beta",i)
                        :compare(b,MinfiValues.inverseLogit2(m),"RatioSet Beta from stored M",i));
                    comparisons++;
                }
            }
        }
        return "{\"status\":\"PASS_COMPLETE_ASSAY_SCAN_AND_AVAILABLE_NATIVE_ACCESSORS\",\"assays\":"+all.size()
            +",\"cells_scanned\":"+scanned+",\"NA\":"+na+",\"NaN\":"+nan+",\"infinities\":"+inf
            +",\"native_accessor_comparisons\":"+comparisons+",\"maximum_absolute_error\":"+maximumError
            +",\"input_addresses\":"+red.rows().size()+",\"raw_probes\":"+rawMeth.rows().size()
            +",\"output_probes\":"+beta.rows().size()+",\"output_samples\":"+beta.columns().size()+",\"per_assay\":"+perAssay
            +",\"independent_normalization_refit\":false,\"whole_paper_reproduced\":false}";
    }
    public static void main(String[] args) throws Exception {
        if (args.length != 1) throw new IllegalArgumentException("Use MinfiMatrixAudit COMPLETE_OUTPUT_DIRECTORY");
        System.out.println(audit(Path.of(args[0])));
    }
}
