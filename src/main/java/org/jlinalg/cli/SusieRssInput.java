/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.DataInputStream;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.Pin;
import static org.jlinalg.cli.AnalysisFileSupport.input;
import static org.jlinalg.cli.FollowupSupport.textReader;
import static org.jlinalg.cli.SusieWorkflowFiles.number;

/** Ordered RSS summary statistics and signed, unphased LD. No variant or allele reconciliation. */
record SusieRssInput(List<String> ids, double[] z, double[][] ld, boolean[] missing, double[] priorWeights) {
    SusieRssInput(List<String> ids, double[] z, double[][] ld, boolean[] missing) {
        this(ids, z, ld, missing, null);
    }

    static final int MAX_VARIANTS = 5_000;
    private static final double EPS = 1e-12;

    static SusieRssInput read(Map<String,String> opts, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        return read(opts, manifest, warnings, false);
    }

    static SusieRssInput forFit(Map<String,String> opts, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        return read(opts, manifest, warnings, true);
    }

    private static SusieRssInput read(Map<String,String> opts, Map<String,Object> manifest, List<String> warnings,
                                      boolean fit) throws IOException {
        double[] prior = null;
        String format = opts.getOrDefault("ld-format","tsv");
        String policy = opts.getOrDefault("missing-z","error");
        if (!Set.of("tsv","plink2").contains(format)) throw new IOException("Choose --ld-format tsv or plink2");
        if (!Set.of("error","zero").contains(policy)) throw new IOException("Choose --missing-z error or zero");
        Pin stats = input(opts,"variants"), matrix = input(opts,"ld");
        String name = matrix.path().getFileName().toString().toLowerCase(Locale.ROOT);
        if (name.matches("(?:.*\\.)?(?:vcor2|r2|r\\^2)(?:\\..*)?"))
            throw new IOException("Squared LD cannot supply signs. Export signed unphased r");

        var ids = new ArrayList<String>();
        var seen = new HashSet<String>();
        var z = new double[MAX_VARIANTS];
        var missing = new boolean[MAX_VARIANTS];
        int replaced = 0;
        try (var reader = textReader(stats.path())) {
            String header = reader.readLine();
            boolean weighted = header != null && header.endsWith("\tprior_weight");
            String fields = weighted ? header.substring(0,header.lastIndexOf('\t')) : header;
            boolean beta = "variant_id\tbeta\tstandard_error".equals(fields);
            if (!beta && !"variant_id\tz".equals(fields))
                throw new IOException("Require variant_id, z or variant_id, beta, standard_error with optional final prior_weight");
            int width = (beta ? 3 : 2) + (weighted ? 1 : 0);
            double weight = 0;
            if (weighted && fit) prior = new double[MAX_VARIANTS];
            for (String line; (line = reader.readLine()) != null;) {
                int index = ids.size();
                if (index >= MAX_VARIANTS) throw new IOException("RSS analyses accept at most 5000 variants per locus");
                String[] row = line.split("\t",-1);
                if (row.length != width) throw new IOException("Unexpected variants width at line "+(index+2));
                String id = row[0];
                SusieWorkflowFiles.exactIdentity(id);
                if (!id.equals(id.strip()) || id.indexOf('\ufffd') >= 0 || !seen.add(id))
                    throw new IOException("Invalid or repeated variant ID at line "+(index+2));
                ids.add(id);
                try {
                    if (weighted) {
                        double w = number(row[width-1]);
                        if (w < 0) throw new IOException("Negative prior weight");
                        weight += w;
                        if (fit) prior[index] = w;
                    }
                    if (beta) {
                        double b = number(row[1]), se = number(row[2]);
                        if (!(se > 0)) throw new IOException("Standard error must be positive");
                        z[index] = b/se;
                        if (!Double.isFinite(z[index]) || (b != 0 && z[index] == 0))
                            throw new IOException("beta/standard_error outside float64 range");
                    } else if (row[1].equals("NA")) {
                        if (!policy.equals("zero"))
                            throw new IOException("Missing z. Supply a score or choose --missing-z zero for the susieR convention");
                        missing[index] = true;
                        ++replaced;
                    } else z[index] = number(row[1]);
                } catch (IOException e) {
                    throw new IOException("Variants line "+(index+2)+". "+e.getMessage(),e);
                }
            }
            if (weighted) {
                if (!(weight > 0) || !Double.isFinite(weight))
                    throw new IOException("Prior weights must have a positive finite total");
                if (!fit) warnings.add("The RSS diagnostic does not use prior_weight. These values were checked and left out of the calculation.");
            }
            manifest.put("summary_columns",List.of(header.split("\t")));
        }
        if (replaced > 0) warnings.add("Replaced "+replaced+" NA z scores with zero by request. Inspect the missing flags.");
        int n = ids.size();
        if (n < 2) throw new IOException("RSS analyses require at least two variants");
        // Reserve space for dense eigendecomposition and subsequent transforms, not just one LD copy.
        Runtime runtime = Runtime.getRuntime();
        long available = runtime.maxMemory() - (runtime.totalMemory()-runtime.freeMemory());
        if (80L*n*n + 8_388_608L > available)
            throw new IOException("Insufficient Java heap for the complete LD matrix and eigendecomposition. Increase -Xmx");
        double[][] ld = new double[n][n];
        if (format.equals("tsv")) text(matrix.path(),ids,ld,"variant_id");
        else binary(matrix.path(),ids,ld,manifest);
        validate(ld,manifest,warnings);
        matrix.check();
        stats.check();
        manifest.put("ld_format",format);
        manifest.put("variants_sha256",stats.sha256());
        manifest.put("ld_sha256",matrix.sha256());
        manifest.put("missing_z_policy",policy);
        manifest.put("missing_z_count",replaced);
        return new SusieRssInput(List.copyOf(ids),Arrays.copyOf(z,n),ld,Arrays.copyOf(missing,n),
                prior == null ? null : Arrays.copyOf(prior,n));
    }

    static double[][] colocLd(Path path, List<String> ids, List<String> warnings) throws IOException {
        double[][] matrix = new double[ids.size()][ids.size()];
        text(path, ids, matrix, "SNP");
        validate(matrix, new HashMap<>(), warnings);
        return matrix;
    }

    private static void text(Path path,List<String> ids,double[][] ld,String key) throws IOException {
        try (var reader = textReader(path)) {
            if (!(key+"\t"+String.join("\t",ids)).equals(reader.readLine()))
                throw new IOException("Require "+key+" then the exact LD column IDs in summary order");
            for (int i=0;i<ld.length;i++) {
                String line = reader.readLine();
                if (line == null) throw new IOException("Incomplete LD matrix. Expected row "+(i+1));
                String[] row = line.split("\t",-1);
                if (row.length != ld.length+1 || !ids.get(i).equals(row[0]))
                    throw new IOException("LD row "+(i+1)+" has wrong width or variant order");
                for (int j=0;j<ld.length;j++) {
                    try {
                        ld[i][j] = number(row[j+1]);
                    } catch (IOException e) {
                        throw new IOException("Invalid LD at row "+(i+1)+", column "+(j+1)+". "+e.getMessage(),e);
                    }
                }
            }
            if (reader.readLine() != null) throw new IOException("Unexpected extra LD rows");
        }
    }

    private static void binary(Path path,List<String> ids,double[][] ld,Map<String,Object> manifest)
            throws IOException {
        if (!path.getFileName().toString().endsWith(".unphased.vcor1.bin"))
            throw new IOException("PLINK 2 requires a signed square *.unphased.vcor1.bin float64 file and its .vars file");
        int n = ld.length;
        if (Files.size(path) != 8L*n*n) throw new IOException("Unexpected length for square float64 PLINK 2 LD");
        Pin names = Pin.read(Path.of(path+".vars"));
        try (var reader = textReader(names.path())) {
            for (int i=0;i<n;i++) if (!ids.get(i).equals(reader.readLine()))
                throw new IOException("PLINK 2 .vars order differs from summary at variant "+(i+1));
            if (reader.readLine()!=null) throw new IOException("Unexpected extra PLINK 2 .vars entries");
        }
        names.check();
        manifest.put("ld_vars_sha256",names.sha256());
        try (var reader = new DataInputStream(Files.newInputStream(path))) {
            var row = ByteBuffer.allocate(n*Double.BYTES).order(ByteOrder.LITTLE_ENDIAN);
            for (double[] values : ld) {
                reader.readFully(row.array());
                row.asDoubleBuffer().get(values);
            }
            if (reader.read()!=-1) throw new IOException("Trailing PLINK 2 binary data");
        }
    }

    private static void validate(double[][] ld,Map<String,Object> manifest,List<String> warnings) throws IOException {
        int adjusted = 0;
        boolean negative = false;
        for (int i=0;i<ld.length;i++) {
            if (Math.abs(ld[i][i]-1) > EPS || !Double.isFinite(ld[i][i]))
                throw new IOException("LD must have a unit diagonal. Check variant "+(i+1));
            if (ld[i][i] != 1) {
                ld[i][i] = 1;
                ++adjusted;
            }
            for (int j=0;j<i;j++) {
                double lower = ld[i][j], upper = ld[j][i];
                if (!Double.isFinite(lower) || !Double.isFinite(upper)
                        || Math.abs(lower)>1+EPS || Math.abs(upper)>1+EPS || Math.abs(lower-upper)>EPS)
                    throw new IOException("Require finite symmetric signed r in [-1,1]. Check LD pair "+(i+1)+", "+(j+1));
                double r = Math.max(-1,Math.min(1,lower));
                if (lower!=r || upper!=r) ++adjusted;
                ld[i][j] = ld[j][i] = r;
                if (r < 0) negative = true;
            }
        }
        manifest.put("ld_rounding_adjustments",adjusted);
        if (adjusted>0) warnings.add("LD rounding affected "+adjusted+" diagonal entries or pairs within 1e-12. "+
                "Used unit diagonal and reflected the lower triangle, bounding correlations to [-1,1].");
        if (!negative) warnings.add("All LD correlations are nonnegative. Confirm that these are signed r values. "+
                "Squared correlations cannot recover allele direction.");
    }
}
