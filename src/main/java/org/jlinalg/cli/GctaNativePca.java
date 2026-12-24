/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.List;
import java.util.Map;
import org.netlib.lapack.Dsyev;
import org.netlib.util.intW;
import static org.jlinalg.cli.GctaWorkflowFiles.*;

/** GCTA 1.94.1 main/grm.cpp, pca(), for one prepared binary relationship matrix. */
final class GctaNativePca {
    private GctaNativePca() { }
    static final String PROFILE = "GCTA1.94.1-GRM-PCA";
    static final String SOLVER = "Java LAPACK DSYEV, lower triangle, double precision";

    static void run(Path root, Map<String,Object> r, Prepared input, Map<String,Object> manifest) throws IOException {
        calculate(root, r, input, false);
        manifest.put("native_source_profile", PROFILE);
        manifest.put("native_solver", SOLVER);
        manifest.put("native_java_version", System.getProperty("java.version"));
    }

    static int components(Map<String,Object> r, int n) {
        return (int)Math.min(n, number(r,"pca_components"));
    }

    // Recreate both exports during VERIFY. Checking the first k eigenpairs alone
    // would leave n-k eigenvalues unchecked and could accept a lower subspace.
    static void calculate(Path root, Map<String,Object> r, Prepared input, boolean verify) throws IOException {
        int n = input.samples().size(), k = components(r, n);
        long cells = (long)n*n;
        if (cells > number(r,"maximum_native_cells") || cells > Integer.MAX_VALUE - 8L)
            throw new IOException("Dense PCA exceeds maximum_native_cells or Java array capacity");
        if (cells > number(r,"maximum_work") / n)
            throw new IOException("Cubic PCA solve exceeds maximum_work");
        if (n > number(r,"maximum_result_rows") || (long)n*k > number(r,"maximum_audit_entries"))
            throw new IOException("PCA exceeds maximum_result_rows or maximum_audit_entries");
        long cap = number(r,"maximum_output_bytes");
        if (n*(6L + 2L*k) > cap)
            throw new IOException("PCA needs more than maximum_output_bytes");

        // GCTA writes float32 entries in row order, including the diagonal.
        // DSYEV reads the lower triangle in column-major order and overwrites
        // it with eigenvectors. Do not transform A or multiply by pair counts.
        double[] a = new double[(int)cells], values = new double[n];
        try (var in = new DataInputStream(new BufferedInputStream(
                Files.newInputStream(root.resolve("inputs/grm0.grm.bin"))))) {
            for (int i=0; i<n; i++) {
                checkInterrupted();
                for (int j=0; j<=i; j++)
                    a[j*n+i] = Float.intBitsToFloat(Integer.reverseBytes(in.readInt()));
            }
            if (in.read()!=-1) throw new IOException("Unexpected trailing GRM entries");
        }
        intW info = new intW(0);
        double[] work = new double[1];
        Dsyev.dsyev("V","L",n,a,0,n,values,0,work,0,-1,info);
        if (info.val!=0 || !Double.isFinite(work[0]) || work[0]<1 || work[0]>Integer.MAX_VALUE-8)
            throw new IOException("PCA eigensolver workspace query failed");
        work = new double[(int)work[0]];
        Dsyev.dsyev("V","L",n,a,0,n,values,0,work,0,work.length,info);
        if (info.val!=0) throw new IOException("PCA eigensolver failed, DSYEV info=" + info.val);
        checkInterrupted();

        Path folder = root.resolve("worker");
        try (var output = new Export(folder.resolve("result.eigenval"), verify, r, cap)) {
            for (int j=n-1; j>=0; j--) output.line(decimal(values[j]));
            cap = output.finish();
        }
        try (var output = new Export(folder.resolve("result.eigenvec"), verify, r, cap)) {
            for (int i=0; i<n; i++) {
                checkInterrupted();
                var id = input.samples().get(i);
                var line = new StringBuilder(id.familyId()).append(' ').append(id.individualId());
                for (int j=n-1; j>=n-k; j--) line.append(' ').append(decimal(a[j*n+i]));
                output.line(line.toString());
            }
            output.finish();
        }
        GctaWorkflowRuntime.checkOutput(folder,number(r,"maximum_output_bytes"));
    }

    private static String decimal(double x) throws IOException {
        if (!Double.isFinite(x)) throw new IOException("Nonfinite native PCA eigenpair");
        return Double.toString(x);
    }

    private static void checkInterrupted() throws InterruptedIOException {
        if (Thread.currentThread().isInterrupted()) throw new InterruptedIOException("PCA interrupted");
    }

    /** Stream the canonical rows to disk or compare them with a saved fit. */
    private static final class Export implements Closeable {
        final InputStream input;
        final OutputStream output;
        final long maxLine;
        long remaining, fileRemaining;

        Export(Path file, boolean verify, Map<String,Object> r, long cap) throws IOException {
            remaining = cap;
            fileRemaining = number(r,"maximum_metadata_bytes");
            maxLine = number(r,"maximum_line_bytes");
            input = verify ? new BufferedInputStream(Files.newInputStream(file)) : null;
            output = verify ? null : new BufferedOutputStream(Files.newOutputStream(file,StandardOpenOption.CREATE_NEW));
        }

        void line(String row) throws IOException {
            byte[] bytes = (row+"\n").getBytes(StandardCharsets.UTF_8);
            if (bytes.length-1 > maxLine) throw new IOException("PCA export exceeds maximum_line_bytes");
            if (bytes.length > remaining || bytes.length > fileRemaining)
                throw new IOException("PCA export exceeds maximum_output_bytes or maximum_metadata_bytes");
            remaining -= bytes.length;
            fileRemaining -= bytes.length;
            if (output!=null) output.write(bytes);
            else if (!java.util.Arrays.equals(bytes,input.readNBytes(bytes.length)))
                throw new IOException("Native PCA recomputation differs from the stored spectrum or vectors");
        }
        long finish() throws IOException {
            if (input!=null && input.read()!=-1) throw new IOException("Trailing native PCA results");
            return remaining;
        }
        @Override public void close() throws IOException {
            if (output!=null) output.close();
            else input.close();
        }
    }

    static void describe(Map<String,Object> report, List<Double> eigenvalues, int k) {
        report.put("verification_scope","Recompute the full native spectrum and all requested vectors from the captured GRM, then check residuals and orthogonality.");
        report.put("native_solver",SOLVER);
        report.put("negative_eigenvalues",eigenvalues.stream().filter(x -> x<0).count());
        double scale = Math.max(Math.abs(eigenvalues.get(0)),Math.abs(eigenvalues.get(eigenvalues.size()-1)));
        double tolerance = 64 * eigenvalues.size() * Math.ulp(scale);
        report.put("boundary_tolerance",tolerance);
        report.put("split_eigenspace",k<eigenvalues.size() && eigenvalues.get(k-1)-eigenvalues.get(k)<=tolerance);
    }
}
