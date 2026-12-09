/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import jdistlib.accelerator.ComputeBackend;
import org.jlinalg.compute.BackendContext;
import org.jlinalg.compute.BackendPolicy;

/** Case/control association with diploid genotype probabilities. */
final class SnptestCli {
    private static final String HEADER = "chromosome snpid rsid position allele_A allele_B n cases controls allele_B_frequency "
            + "loglik_null loglik_additive beta_add se_add lrt_add p_add loglik_full beta_g_ref se_g_ref beta_gxe se_gxe "
            + "cov_g_gxe lrt_interaction p_interaction lrt_joint p_joint status";
    private static final Set<String> OPTIONS = Set.of("gen","sample","pheno","covariates","interaction",
            "chromosome","min-samples","minimum-predictor-count","out");
    private static final String HELP = """
            snptest newml --gen FILE --sample FILE --pheno NAME --out NEW
              [--chromosome 1..22] [--covariates C1,C2] [--interaction CARRIER]
              [--exclude-samples FILE] [--min-samples N] [--minimum-predictor-count COUNT]
            Tests an additive allele_B effect by diploid genotype-probability logistic likelihood.
            GEN rows have SNPID rsID position allele_A allele_B [P(AA) P(AB) P(BB)] per sample.
            Prefix rows with the chromosome or supply --chromosome. GEN and SAMPLE can be gzipped.
            Provide Oxford SAMPLE headers with a type B 0/1 phenotype, type C continuous and D
            categorical covariates. Use NA for missing entries. Repeat --exclude-samples for ID_1 lists with one ID per line.
            --interaction adds a 0/1 carrier main effect and SNP x carrier term. Results include
            the common additive test, 1-df interaction test and 2-df joint test on the same people.
            --min-samples defaults to 100 and --minimum-predictor-count defaults to 0.
            See results.tsv, sample-qc.tsv, manifest.yaml and WARNINGS.md for unusable variants and corrective action.
            snptest newml-original --help gives the separate upstream software requirements.
            """;
    private SnptestCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help") || args[0].equals("help")) { out.print(HELP); return 0; }
        String op = args[0];
        String[] tail = Arrays.copyOfRange(args,1,args.length);
        if (op.endsWith("-original")) return SnptestOriginal.run(op,tail,out,err);
        if (!op.equals("newml")) { err.println("FAIL2. Unknown snptest operation. See snptest --help."); return 2; }
        if (tail.length == 1 && tail[0].equals("--help")) { out.print(HELP); return 0; }
        try {
            var excludeFiles = new ArrayList<Path>();
            var flags = new ArrayList<String>();
            for (int i=0;i<tail.length;i++) {
                if (tail[i].equals("--exclude-samples")) {
                    if (++i==tail.length || tail[i].startsWith("--")) throw new IllegalArgumentException("--exclude-samples requires an ID_1 list");
                    excludeFiles.add(Path.of(tail[i]));
                } else flags.add(tail[i]);
            }
            var options = FollowupSupport.options(flags.toArray(String[]::new), OPTIONS);
            return VariantScoreAnalysis.execute("snptest", op, options, out, err,
                    (dir,manifest,warnings) -> scan(options,excludeFiles,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See snptest --help.");
            return 2;
        }
    }

    private static void scan(Map<String,String> options, List<Path> excludeFiles, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        Path gen = Path.of(FollowupSupport.required(options,"gen"));
        Path sample = Path.of(FollowupSupport.required(options,"sample"));
        var inputHashes = new LinkedHashMap<Path,String>();
        for (Path input : List.of(gen,sample)) inputHashes.put(input, FollowupSupport.hash(input));
        var excludedIds = new HashSet<String>();
        var excludeHashes = new LinkedHashMap<String,String>();
        for (Path path : excludeFiles) {
            String hash = FollowupSupport.hash(path);
            inputHashes.put(path,hash);
            excludeHashes.put(path.toString(),hash);
            excludedIds.addAll(SnptestInputs.excluded(path));
        }
        String chr = options.containsKey("chromosome") ? SnptestInputs.chromosome(options.get("chromosome")) : null;
        int minSamples = FollowupSupport.integer(options,"min-samples",100,1,Integer.MAX_VALUE);
        double minCount = FollowupSupport.number(options,"minimum-predictor-count",0);
        if (minCount < 0) throw new IOException("--minimum-predictor-count must be nonnegative.");
        String modifier = options.get("interaction");
        var samples = SnptestInputs.samples(sample,FollowupSupport.required(options,"pheno"),
                SnptestInputs.covariates(options.get("covariates")),modifier,excludedIds);
        var backend = BackendContext.select(BackendPolicy.CPU).backend();
        var counts = new TreeMap<String,Integer>();
        var nullCache = new NullCache();
        int nVariants = 0, sparseStrata = 0;
        long lowMass = 0, partialMass = 0;
        try (var reader = FollowupSupport.textReader(gen);
             var table = VariantScoreAnalysis.output(dir,"results.tsv",HEADER.split(" "));
             var qc = VariantScoreAnalysis.output(dir,"sample-qc.tsv","chromosome","snpid","rsid","position","allele_A","allele_B",
                     "eligible_low_mass","eligible_partial_mass","noncarrier_cases","noncarrier_controls",
                     "carrier_cases","carrier_controls","smallest_outcome_cell")) {
            String line;
            while ((line = reader.readLine()) != null) {
                nVariants++;
                SnptestInputs.Variant v;
                try { v = SnptestInputs.variant(line,samples,chr); }
                catch (IOException ex) { throw new IOException("GEN variant row "+nVariants+". "+ex.getMessage(),ex); }
                lowMass += v.lowMass();
                partialMass += v.partialMass();
                int smallest = Math.min(v.cases(),v.indices().length-v.cases());
                Object[] qcRow = {v.chromosome(),v.snpid(),v.rsid(),v.position(),v.a(),v.b(),v.lowMass(),v.partialMass(),"NA","NA","NA","NA",smallest};
                if (v.data().carrier()!=null) {
                    int[] cells = new int[4];
                    for (int i=0;i<v.indices().length;i++) {
                        int cell = 2*(int)v.data().carrier()[i]+(v.data().outcome()[i]==1 ? 0 : 1);
                        cells[cell]++;
                    }
                    for (int c=0;c<4;c++) qcRow[8+c]=cells[c];
                    smallest=Arrays.stream(cells).min().orElseThrow();
                    qcRow[12]=smallest;
                }
                if (smallest<5) sparseStrata++;
                qc.printRecord(qcRow);
                Object[] row = row(v,minSamples,minCount,nullCache,backend);
                counts.merge((String)row[row.length-1],1,Integer::sum);
                table.printRecord(row);
            }
        }
        if (nVariants == 0) throw new IOException("Provide a GEN file with at least one variant row.");
        for (var entry : inputHashes.entrySet()) {
            if (!FollowupSupport.hash(entry.getKey()).equals(entry.getValue())) throw new IOException("Input changed during association.");
        }
        manifest.put("gen_sha256",inputHashes.get(gen)); manifest.put("sample_sha256",inputHashes.get(sample));
        manifest.put("exclude_samples_file_sha256",excludeHashes);
        manifest.put("sample_records",samples.y().length); manifest.put("excluded_sample_records",samples.excluded());
        manifest.put("incomplete_sample_records",samples.missing()); manifest.put("null_design",samples.columns());
        manifest.put("effect_allele","allele_B"); manifest.put("min_samples",minSamples);
        manifest.put("minimum_minor_expected_allele_count",minCount);
        manifest.put("variants_with_outcome_cell_below_five",sparseStrata);
        manifest.put("variant_rows",nVariants); manifest.put("variant_status_counts",counts);
        manifest.put("eligible_genotype_records_below_mass_0.1",lowMass);
        manifest.put("eligible_genotype_records_conditioned_with_mass_outside_rounding",partialMass);
        if (sparseStrata>0) warnings.add(sparseStrata+" variant row(s) had fewer than five cases or controls in an analyzed group. Check sample-qc.tsv for empty or sparse carrier strata and interpret asymptotic p-values cautiously.");
        if (samples.unknownExclusions()>0) warnings.add(samples.unknownExclusions()+" excluded IDs were absent. Check ID_1 and the sample list.");
        if (lowMass>0) warnings.add(lowMass+" otherwise eligible genotype records had mass below 0.1 and were omitted. Check missingness and compare n across variants.");
        if (partialMass>0) warnings.add(partialMass+" retained genotype records had mass outside 1 ± 0.002. The fit conditioned on the supplied nonmissing mass. Check the probability producer and missingness policy.");
        for (var entry : counts.entrySet()) if (!entry.getKey().equals("OK")) {
            warnings.add(entry.getValue()+" variant row(s) report "+entry.getKey()+". "+action(entry.getKey()));
        }
    }

    private static String action(String status) {
        if (status.equals("INSUFFICIENT_SAMPLES")) return "Check missingness, exclusions and --min-samples.";
        if (status.equals("LOW_MINOR_COUNT")) return "Review the expected minor allele count and --minimum-predictor-count.";
        if (status.equals("ONE_OUTCOME_CLASS")) return "Check case/control coding and complete-case counts.";
        if (status.equals("CONSTANT_GENOTYPE")) return "Check allele coding and genotype variation among included samples.";
        if (status.contains("NONREGULAR")) return "The null genetic score design is rank deficient after covariate adjustment. Check dosage variation within carrier groups and collinearity. Regular likelihood-ratio inference is unavailable.";
        return "Review small or separated strata, covariate collinearity, genotype support and convergence before inference. Unavailable estimates are NA.";
    }

    private static final class NullCache {
        int[] indices;
        SnptestLikelihood.Fit fit;
        String failure;
        SnptestLikelihood.Fit get(SnptestInputs.Variant v, ComputeBackend backend) throws SnptestLikelihood.FitFailure {
            if (!Arrays.equals(v.indices(),indices)) {
                indices = v.indices();
                fit = null; failure = null;
                try { fit = SnptestLikelihood.baseline(v.data(),backend); }
                catch (SnptestLikelihood.FitFailure ex) { failure = ex.getMessage(); }
            }
            if (failure != null) throw new SnptestLikelihood.FitFailure(failure);
            return fit;
        }
    }

    private static Object[] row(SnptestInputs.Variant v, int minSamples, double minCount, NullCache cache,
                                ComputeBackend backend) {
        int n = v.indices().length;
        Object[] fields = { v.chromosome(), v.snpid(), v.rsid(), v.position(), v.a(), v.b(), n, v.cases(),
                n-v.cases(), n==0 ? "NA" : v.frequency(), "NA","NA","NA","NA","NA","NA","NA","NA","NA",
                "NA","NA","NA","NA","NA","NA","NA","OK" };
        String stage = "NULL";
        try {
            if (n < minSamples) throw new SnptestLikelihood.FitFailure("INSUFFICIENT_SAMPLES");
            if (v.cases()==0 || v.cases()==n) throw new SnptestLikelihood.FitFailure("ONE_OUTCOME_CLASS");
            if (2.0*n*Math.min(v.frequency(),1-v.frequency()) < minCount) throw new SnptestLikelihood.FitFailure("LOW_MINOR_COUNT");
            var baseline = cache.get(v,backend);
            fields[10] = baseline.logLikelihood();
            boolean constant = true;
            for (int i=1; i<n && constant; i++) constant=Arrays.equals(v.data().probability()[0],v.data().probability()[i]);
            if (constant) throw new SnptestLikelihood.FitFailure("CONSTANT_GENOTYPE");
            int g = baseline.coefficients().length;
            stage = "ADDITIVE";
            var add = SnptestLikelihood.extend(v.data(),baseline,false,backend);
            fields[11]=add.logLikelihood(); fields[12]=add.coefficients()[g]; fields[13]=add.se(g);
            double additive = SnptestLikelihood.likelihoodRatio(baseline,add);
            fields[14]=additive; fields[15]=SnptestLikelihood.tail(additive,1);
            if (v.data().carrier()!=null) {
                stage = "JOINT";
                if (!SnptestLikelihood.fullExpectedRank(v.data(),baseline,true,backend)) {
                    throw new SnptestLikelihood.FitFailure("NONREGULAR_NULL_DOSAGE_RANK");
                }
                stage = "INTERACTION";
                var full = SnptestLikelihood.extend(v.data(),add,true,backend);
                fields[16]=full.logLikelihood(); fields[17]=full.coefficients()[g]; fields[18]=full.se(g);
                fields[19]=full.coefficients()[g+1]; fields[20]=full.se(g+1);
                fields[21]=full.covariance()[g*full.coefficients().length+g+1];
                double interaction = SnptestLikelihood.likelihoodRatio(add,full), joint = SnptestLikelihood.likelihoodRatio(baseline,full);
                fields[22]=interaction; fields[23]=SnptestLikelihood.tail(interaction,1);
                fields[24]=joint; fields[25]=SnptestLikelihood.tail(joint,2);
            }
        } catch (SnptestLikelihood.FitFailure ex) {
            fields[26] = stage.equals("NULL") ? ex.getMessage() : stage+"_"+ex.getMessage();
        }
        return fields;
    }
}
