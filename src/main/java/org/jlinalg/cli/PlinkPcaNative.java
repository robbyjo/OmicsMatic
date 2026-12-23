/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.genetics.GeneticPrincipalComponents;
import org.jlinalg.cli.PlinkQcInputs.Id;
import static org.jlinalg.cli.PlinkPcaCli.*;
import static org.jlinalg.cli.FollowupSupport.*;

/** Explicit native BED PCA. A fit and any projections share a fixed, audited reference. */
final class PlinkPcaNative {
    private PlinkPcaNative() { }

    static final String HELP = """
        plink-tools --task pca --engine native --pca-weights plink1|plink2
          --bfile BED_PREFIX --samples PCA_SAMPLES.tsv --variants DECLARED_PANEL.txt
          --algorithm exact|approx --components K --pca-missing pairwise|mean
          --missing-genotypes error|allow --minimum-reference-calls INTEGER_AT_LEAST_2
          --genome-build GRCh37|GRCh38|unspecified --chromosome-scope autosomes
          --unresolved-alleles error|exclude [--project-samples TARGETS.tsv] --out NEW
          [--maximum-quality-products 500000000] [--maximum-relative-eigen-residual 1e-7]
        Java hard-call fit with independent fitted and frequency-reference masks as below.
        PLINK1 weights require pairwise. PLINK2 weights support either policy.
        Targets are non-fitted samples in the same fileset, header fid and iid separated by a tab.
        Missing centered target values contribute zero. Inspect projected.tsv and WARNINGS.md.
        Randomized PCA requires plink2 weights, mean imputation, a positive --seed and an explicit
        --maximum-relative-eigen-residual. Supply at least 2*K*(K+1) markers. The reported
        spectrum is compressed. See docs/literature/plink-approx-pca.md and plink-genetic-pca.md.
        """;

    static int run(PlinkToolsCli.Parsed parsed, PrintStream output, PrintStream error) {
        var o = parsed.options();
        return VariantScoreAnalysis.execute("plink-tools", "pca", o, output, error, (out, manifest, warnings) -> {
            PlinkToolsCli.validateOptions(o, PlinkPcaCli.ALLOWED);
            for (String key : List.of("home","threads","timeout-seconds","memory-mib"))
                if (o.containsKey(key)) throw new IOException("Omit --"+key+" for native PCA");
            String profile = choice(o, "pca-weights", Set.of("plink1","plink2"));
            boolean approximate = choice(o, "algorithm", Set.of("exact","approx")).equals("approx");
            if (!approximate && o.containsKey("seed")) throw new IOException("Omit --seed for native exact PCA");
            int seed = approximate ? integer(o, "seed", null) : 0;
            choice(o, "genome-build", Set.of("GRCh37","GRCh38","unspecified"));
            choice(o, "chromosome-scope", Set.of("autosomes"));
            String missing = choice(o, "pca-missing", Set.of("mean","pairwise"));
            if (approximate && (!profile.equals("plink2") || !missing.equals("mean")
                    || !o.containsKey("maximum-relative-eigen-residual")))
                throw new IOException("For randomized PCA set --pca-weights plink2, --pca-missing mean, "
                        + "--seed and an explicit --maximum-relative-eigen-residual");
            if (profile.equals("plink1") && !missing.equals("pairwise"))
                throw new IOException("Use --pca-missing pairwise with PLINK1 weights");
            String calls = choice(o, "missing-genotypes", Set.of("allow","error","upstream"));
            String unresolved = choice(o, "unresolved-alleles", Set.of("error","exclude"));
            int minimum = integer(o, "minimum-reference-calls", null);
            int k = integer(o, "components", null), cap = integer(o, "maximum-components", 100);
            if (minimum < 2 || k > cap || cap > 1000)
                throw new IOException("Require minimum-reference-calls >= 2 and components <= maximum-components <= 1000");
            double tolerance = Double.parseDouble(o.getOrDefault("maximum-relative-eigen-residual","1e-7"));
            if (!Double.isFinite(tolerance) || tolerance <= 0 || tolerance >= 1)
                throw new IOException("Use --maximum-relative-eigen-residual strictly between zero and one");
            var bounds = new PlinkGlmInputs.Bounds(integer(o,"maximum-samples",100000),
                integer(o,"maximum-variants",2000000), positive(o,"maximum-cells",500000000L),
                mib(o,"maximum-metadata-mib",512), mib(o,"maximum-retained-mib",512),
                integer(o,"maximum-line-bytes",16384), mib(o,"maximum-bed-mib",65536),
                mib(o,"maximum-samples-mib",64));
            if (bounds.line() < 64) throw new IOException("Set --maximum-line-bytes to at least 64");
            long products = positive(o, "maximum-quality-products", 500000000L);
            long reportBytes = mib(o, "maximum-report-mib", 4096);
            Path prefix = path(o,"bfile"), samples = path(o,"samples"), panel = path(o,"variants");
            for (Path file : List.of(Path.of(prefix+".bed"),Path.of(prefix+".bim"),Path.of(prefix+".fam"),samples,panel))
                if (!Files.isRegularFile(file)) throw new NoSuchFileException(file.toString());
            snapshotRecipe(parsed,out);
            Path staging = Files.createDirectory(out.resolve("admission"));
            var p = PlinkPcaInputs.prepare(prefix,samples,panel,staging,unresolved,
                    calls.equals("error") ? "error" : "upstream",minimum,bounds);
            var hashes = new TreeMap<>(p.bed().inputHashes());
            hashes.put("PCA_samples",p.sampleHash());
            hashes.put("PCA_panel",p.panelHash());
            manifest.put("engine","native-java");
            manifest.put("input_sha256",hashes);
            manifest.put("pca_settings",new TreeMap<>(o));
            manifest.put("fitted_samples",p.basis().size());
            manifest.put("frequency_reference_samples",p.reference().size());
            manifest.put("panel_markers",p.panel().size());
            GeneticPrincipalComponents.Model model;
            if (approximate) {
                var fit = PlinkPcaFit.approximate(p,prefix,bounds,k,seed,products);
                model = fit.model();
                manifest.put("sketch_columns",fit.sketchColumns());
                manifest.put("matrix_products",fit.work());
                manifest.put("estimated_bytes",fit.bytes());
                manifest.put("spectrum_scope","compressed");
                warnings.add("WARNING. Randomized PCA reports a compressed spectrum. On success inspect eigen-quality.tsv. "
                        + "Small residuals alone do not establish recovery of the leading subspace. "
                        + "Check seed stability and LD pruning before interpreting ancestry coordinates.");
                if (p.basis().size() <= 5000)
                    warnings.add("For 5,000 or fewer samples PLINK recommends checking exact PCA when feasible.");
                quality(fit.relativeResiduals(),model,out,tolerance,manifest);
            } else {
                model = PlinkPcaFit.fit(p,prefix,bounds,k,missing,products);
                diagnostic(model,out,tolerance,manifest);
            }
            if (calls.equals("upstream")) warnings.add("The legacy upstream missing-call setting means allow here. Java used the specified missingness policy without an external program.");
            if (p.calls().values().stream().anyMatch(c -> c.basisMissing() > 0 || c.referenceMissing() > 0))
                warnings.add("Missing calls were present. Check variant-reference.tsv for fitted and frequency sample counts.");
            if (Arrays.stream(model.spectrum()).anyMatch(v -> v < -model.spectrum()[0]*1e-10))
                warnings.add("The relationship matrix has negative eigenvalues. Inspect spectrum.tsv and pairwise coverage before interpreting the retained axes.");
            GeneticPrincipalComponents.Projection projected = null;
            if (o.containsKey("project-samples")) {
                Path file = path(o,"project-samples");
                String digest = hash(file);
                var targets = targets(file,p,bounds);
                if (!hash(file).equals(digest)) throw new IOException("Projection roster changed while reading");
                hashes.put("PCA_targets",digest);
                projected = PlinkPcaFit.project(p,prefix,bounds,model,targets);
                long empty = Arrays.stream(projected.observedVariants()).filter(n -> n == 0).count();
                long incomplete = Arrays.stream(projected.observedVariants()).filter(n -> n < p.panel().size()).count();
                if (incomplete > 0 && calls.equals("error"))
                    throw new IOException("Projection targets have missing genotypes. Review calls or explicitly allow missingness");
                if (incomplete > 0) warnings.add(incomplete+" projection targets have missing calls. Centered missing values contribute zero. "
                        +empty+" have no observations and receive NA coordinates. Review projected.tsv.");
                if (approximate)
                    warnings.add("Randomized projections can differ from fitted coordinates even on training genotypes. "
                            + "Check the relative residual for each component before combining these scores.");
                if (missing.equals("pairwise"))
                    warnings.add("Projection always uses a fixed mean-imputed linear transform. It may differ from pairwise fitting even on training genotypes.");
                if (targets.stream().anyMatch(p.reference()::contains))
                    warnings.add("Some projection targets belong to the declared frequency reference and affect its frequencies. Check sample-reference.tsv.");
                manifest.put("projected_samples",targets.size());
                manifest.put("unscored_targets",empty);
            }
            PlinkPcaOutput.write(out,p,model,profile,projected);
            samples(p,out);
            Files.copy(staging.resolve("variant-reference.tsv"),out.resolve("variant-reference.tsv"));
            PlinkPcaInputs.verify(p,staging);
            verifyRecipe(parsed);
            removeTree(staging);
            try (var reports = Files.list(out)) {
                for (Path file : reports.toList())
                    if (Files.size(file)>reportBytes) throw new IOException(file.getFileName()+" exceeds --maximum-report-mib");
            }
        });
    }

    private static Path path(Map<String,String> options,String key) {
        return Path.of(required(options,key)).toAbsolutePath().normalize();
    }

    private static List<Id> targets(Path file,PlinkPcaInputs.Prepared p,PlinkGlmInputs.Bounds b) throws IOException {
        if (Files.size(file) > b.cohort()) throw new IOException("Projection roster exceeds --maximum-samples-mib");
        var mapping = new HashMap<Id,Id>();
        for (var sample : p.bed().samples().values()) mapping.put(sample.original(),sample.staged());
        var result = new LinkedHashSet<Id>();
        try (var in = PlinkGlmInputs.limited(file,b.cohort())) {
            if (!"fid\tiid".equals(PlinkGlmInputs.line(in,b.line())))
                throw new IOException("Expected tab-separated fid and iid header in --project-samples");
            for (String line; (line=PlinkGlmInputs.line(in,b.line()))!=null;) {
                String[] row = line.split("\t",-1);
                Id id = row.length==2 ? mapping.get(new Id(row[0],row[1])) : null;
                if (id==null || p.basis().contains(id) || !result.add(id))
                    throw new IOException("Supply unique non-fitted FAM pairs in --project-samples. Check row "+(result.size()+2));
            }
        }
        if (result.isEmpty()) throw new IOException("Supply at least one target pair");
        return List.copyOf(result);
    }

    private static void diagnostic(GeneticPrincipalComponents.Model model, Path out, double tolerance,
                                   Map<String,Object> manifest) throws IOException {
        double[] matrix = model.relationshipMatrix(), values = model.spectrum();
        double[][] vectors = model.fittedCoordinates();
        double[] residuals = new double[model.options().components()];
        for (int c = 0; c < residuals.length; c++) {
            double norm = 0, error = 0;
            for (int i=0; i<vectors.length; i++) {
                double dot = 0;
                for (int j=0; j<vectors.length; j++) dot += matrix[i*vectors.length+j]*vectors[j][c];
                error = Math.hypot(error,dot-values[c]*vectors[i][c]);
                norm = Math.hypot(norm,vectors[i][c]);
            }
            residuals[c] = error/(values[c]*norm);
        }
        quality(residuals,model,out,tolerance,manifest);
    }

    private static void quality(double[] residuals, GeneticPrincipalComponents.Model model, Path out,
                                double tolerance, Map<String,Object> manifest) throws IOException {
        double maximum = 0;
        try (var audit = VariantScoreAnalysis.output(out,"eigen-quality.tsv","component","relative_residual","tolerance","accepted")) {
            for (int c = 0; c < residuals.length; c++) {
                double relative = residuals[c];
                if (!(relative<=tolerance)) throw new IOException("PC"+(c+1)+" relative eigen-residual "+relative+" exceeds "+tolerance+". Check rank, conditioning and the chosen algorithm. No automatic retry");
                maximum = Math.max(maximum,relative);
                audit.printRecord(c+1,relative,tolerance,true);
            }
        }
        manifest.put("maximum_relative_eigen_residual",maximum);
        manifest.put("maximum_orthogonality_error",model.maximumOrthogonalityError());
    }
}
