/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Statistical operations on study tables. Each analysis records the exact input digest. */
final class StudyStatsCli {
    private StudyStatsCli() { }

    static final String HELP = """
            study-stats OPERATION --input TSV --out NEW
              ranknorm --values COL[,COL...] [--by COL[,COL...]] [--offset 0.375] [--ties average|min|max|first|last]
                RNOmni inverse normal scores per column within each stratum.
              sumz --p COL [--weight COL | --sample-size COL] [--by COL[,COL...]] [--log-input true|false]
                metap weighted Stouffer combination of independent, aligned upper-tail probabilities.
              pcor --values COL,COL[,COL...] [--method pearson|spearman|kendall] [--by COL[,COL...]]
                ppcor partial correlations for every pair, conditioning on every other listed column.
              eigenmt [--window 200] [--variance 0.99]
                Effective test count for one cis region. Put variant first and diploid sample dosages in order.
              eigenmt-adjust
                Input gene, variant, nominal_p and effective_tests. Minimum per gene then BH across genes.
              adc-duplicates --source con --missing FILE.imiss --uds TABLE --mds TABLE
                Supply an ADC KING .con as --input and authorized visit tables (tab or comma).
                Use --source psam alone with a post-review #IID SEX file to check renamed IDs.
                Never pass the script-01b.txt diagnostic to PLINK. See docs/literature/adc-duplicates.md.
              king-cohorts --source kin0|con|seg|king227 --roster TSV --prefer-group LABEL [--review TSV]
                Read a headered KING report as --input. For the private original Windows runtime
                use --source king227 --input FILE.bed --king EXE --report seg|con [--timeout SECONDS].
                Supply FID IID GROUP in roster order. Review pairs before choosing which samples to keep.
                For P130 check second-ids.txt separately. See docs/literature/king-cohorts.md.
              unrelated --roster TSV (--degree N | --threshold X) [--max-states 1000000]
                Exact maximum unrelated set. Roster header id. Pair columns id1,id2 and either degree (<=N)
                or relatedness (>X). Unlisted pairs count as unrelated. Include isolated samples in the roster.
              lassosum2 --ld TSV [--delta 0.001,0.01,0.1,1] [--nlambda 30] [--lambda-min-ratio 0.01]
                Options --dfmax 200000 --tol 0.00001 --maxiter 1000. Input variant,beta,beta_se,n_eff.
                LD variant1,variant2,r with unit diagonals and signed correlations in one triangle.
              winnerscurse --rscript FILE [--seed 1998] [--timeout-seconds 3600]
                Original winnerscurse 0.1.1 BR_ss bootstrap on variant,beta,se discovery statistics.
              multinom [--control WT] [--reference SITE] [--adjust COL,...] [--maxiter 100]
                Independent rows with id, site, group and numeric covariates. Default reference is the
                unique modal control site. Returns Wald intervals, contrasts and fitted probabilities.
              multinom-adjust --across sites|genes
                BH within tumor and group over sites per gene or genes per site. Input tumor,gene,site,group,p.
              mice --rscript FILE [--imputations 5] [--iterations 5] [--donors 5] [--seed 1998]
                Numeric features and id. Mark missing cells NA. Requires mice 3.20.0.
                Optional --timeout-seconds 3600. See docs/quant-methods.md for both analyses.
              mediation [--adjust COL,...] [--sims 500] [--seed 1998] [--control 0] [--treat 1]
                Numeric exposure, mediator and outcome. Ordinary pairs bootstrap for two linear regressions.
              car --outcome COL --add COL[,COL...] [--adjust COL[,COL...]]
                Partial F test in anova.tsv and ML likelihood ratio in results.tsv for nested linear models.
              clustimpute --rscript FILE [--clusters 8] [--iterations 10] [--seed 150519]
                ID column id and numeric features. Use NA for missing cells. Writes imputed.tsv.
              nbclust --rscript FILE [--max-clusters 8] [--seed 150519]
                Votes across k-means cluster counts for complete id and feature columns.
              factoextra --rscript FILE
                Centered and scaled PCA of complete features after id. Writes scores, variables and variance.
              mclust-java [--seed 220224] [--assignments true|false]
                Native two-component E/V mixtures per marker with empirical signal-to-noise ratios.
                Supply id and finite marker columns. Keep input order. See docs/literature/marker-mixture.md.
              mclust --rscript FILE [--seed 220224]
                ID column id and marker intensities. Two-component mixture and signal-to-noise per marker.
              gxeprs --rscript FILE [--family quantitative|binary] [--iterations 1000] [--seed 150519]
                id, outcome, environment, additive, interaction and optional numeric covariates.
                All five R operations allow --timeout-seconds 3600. See docs/trait-evidence.md for versions.
              genpwr
                Scenario columns id,family,n,maf,effect,alpha,true_model,test_model. Add sd_y for linear
                or case_rate for logistic. Logistic effect is an odds ratio. See docs/gwas-models.md.
              he | greml-ldms | mph-original --outcome COL [--adjust COL[,COL...]] --grms TSV
                Trait table needs id. Supply disjoint, precomputed MPH GRM strata in name,prefix order.
                he uses one zero-start MINQUE step. greml-ldms fits joint unconstrained REML in Java.
                mph-original additionally requires --binary FILE --release 0.53.2|0.54.0 on Linux x86-64.
                Optional --start 0.5 --iterations 20 --tolerance 0.01 --vectors 100 --seed 42 --threads 1
                --timeout-seconds 3600. Keep original output private. See docs/trait-models.md.
              regions --polygons TSV [--scale X]
                Cells with image, cell, x, y. Vertices with image, region, x, y. Scale vertices to cell units.
              nb-counts --reference LABEL [--adjust COL]
                Fit count ~ group + log(area) for two groups with optional numeric adjustment.
              vqtl --outcome COL --genotype COL [--adjust COL[,COL...]] [--by COL[,COL...]] [--id COL]
                Brown-Forsythe and deviation regression on genotype calls 0,1,2. Adjust traits before testing.
              pair-meta --effect COL --se COL --id COHORT [--by COL[,COL...]]
                Two independent cohort estimates per contrast. Fixed and random (REML) effects.
              mr-pca --ld TSV
                Supply variant, beta_x, beta_y and se_y in signed LD matrix order. One harmonized region per run.
              balance --id COL --target COL --values COL[,COL...]
                Entropy balance controls (0) to target means (1). Use numeric columns and unique IDs.
              dominance
                General dominance from a labelled correlation matrix, outcome first and 2 to 16 predictors.
              forest [--pool none|fixed]
                Supply group, effect and se for one contrast. Draw 95% intervals. No pooling by default.
              simplem [--quant 0.995]
                hscovar effective test count. Supply a labelled square correlation matrix with row IDs first.
              ptdt --child COL --mother COL --father COL [--by COL[,COL...]] [--id COL]
                Trio deviations in units of the sample SD of midparent scores. Two-sided t test within group.
              ptdt-summary --mean COL --se COL --n COL
                Two-sided t tests and intervals from published standardized deviations and standard errors.
              auc-se --auc COL --positive COL --negative COL
                auctestr Hanley-McNeil standard errors for published AUC estimates.
              compare --outcome COL --add COL[,COL...] [--adjust COL[,COL...]] [--family gaussian|binomial]
                Fit nested models on the same observations. Gaussian partial R-squared and likelihood ratio,
                or logistic likelihood ratio with AUC and standard errors. Enter numeric predictors, no intercept.
              brain-coloc --source quantitative|case-control|p183
                P183 aligned 20-column QTL and GWAS table, one trait. Default --qtl-n 2865.
                Quantitative requires --gwas-n N (0 replays the original first-probe N2 rule).
                Case-control requires --cases N --controls N. See brain-coloc.md.
                Use --source p183 with the original mmc2.xlsx for the published tables only.
              joint-leads --source scan|models|filter|r010
                Scan L=2..10 with --ld LD.tsv and either --rscript FILE [--library DIR] [--timeout 3600]
                for susieR 0.12.35 or --fits fits.tsv for saved summaries. For models also supply
                --samples participants.tsv with aligned dosages. Filter takes initial joint statistics.
                R010 reads only the original workbook and audits refits. Read WARNINGS.md and joint-leads.md.
              genetic-parallel --method pca|fa --sampling V.tsv [--covariance full|diagonal]
                Input named S_Stand with unit diagonal and matching V_Stand in lower triangle
                column order. Defaults --replicates 1000 --percentile 0.95 --seed 150519.
                Optional --audit true saves normals and FA triangles. FA requires --rscript FILE with
                Matrix and psych [--timeout 3600]. Review WARNINGS.md and genetic-parallel.md.
              binomial --source table|p144
                Test counts using greater, less, two.sided or strict.greater. Supply a TSV with
                family, id, successes, trials, probability, alternative, tests and rule, or the
                original P144 Supplementary Tables 1-5 workbook. See binomial-enrichment.md for
                the rules and audit limits. Review WARNINGS.md before interpreting adjusted P.
              mr-replication --source r053|tables
                R053 reads the original AJHG workbook, Tables S1 to S9. For prepared data use
                --source tables --input instruments.tsv --map cells.tsv [--signals signals.tsv].
                Fit Wald or IVW estimates, adjust by stage, outcome and cell, and trace replication
                to the maximum supplied PPH4. Review exclusions and WARNINGS.md before interpreting
                results. See docs/literature/mr-replication.md for the required alignment and units.
              homlof-discovery --profile r044 --input SUPPLEMENT.xlsx [--step 100]
                --profile counts --input GENES.tsv --population N [--targets TARGETS.tsv]
                --profile participants --input ROSTER.tsv --carriers PAIRS.tsv [--targets TARGETS.tsv]
                  [--compare-groups true] [--seed 1] [--replicates 25] [--match-replicates 10000]
                Always supply --out NEW. A full roster includes participants without any reported gene.
                Summary counts provide exact expected values only. See docs/literature/homlof-discovery.md.
              population-frequency --profile annotate|r048 --panels TSV --build GRCh37|GRCh38
                Supply variant_id keys CHROM:POS:REF:ALT and local population VCFs.
                For annotate use optional --max-af P --relation lt|le on all supplied populations.
                For r048 add study_af call_rate diff_p hwe_control_p hwe_case_p. See screening.tsv.
              population-frequency --profile r037 --input SUPPLEMENT.xlsx
                Audit Table.S5 reported population frequencies. See docs/literature/population-frequency.md.
              genotype-compare --source counts|p042|signatures
                Compare diploid genotype counts with a two-by-three Pearson test.
                counts uses cohort,wt,hetero,homo and --index COHORT. Optional --top-wt N --top-carriers N.
                p042 reads the original P042 ST12 workbook and compares published Figure 2g cohorts.
                signatures reads tumor_id,gdel and optional normal_control. Add --scores TSV with
                tumor_id,v3_2,v3_13 to rank cases in descending bins [--bin-size 30].
                Check genotype frequencies, expected counts and WARNINGS.md. See genotype-comparison.md.
              fisher-table [--max-work 10000000]
                Exact two-sided test for a rectangular table. TSV with TABLE ROW COLUMN COUNT.
                Include every cell, even zeros. Read fisher.tsv, work.tsv and WARNINGS.md.
                See docs/literature/fisher-tables.md. Restore missing input on exit 3.
              fisher --counts A,B,C,D
                Two-sided Fisher exact test on 2 x 2 counts in row order. One comparison per input row.
              Use one observation per row and finite numeric fields. Supply a new output directory.
              Review WARNINGS.md when present. Fix invalid inputs after FAIL2 and restore missing inputs after SKIP3.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || "help".equals(args[0]) || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            out.print(StudyStatsEnFusion.HELP);
            out.print(SiriCli.HELP);
            out.print(RetentionQtlCli.HELP);
            out.print(MaxEntScanCli.HELP);
            return 0;
        }
        try {
            String op = args[0];
            if ("enfusion".equals(op)) return StudyStatsEnFusion.run(args,out,err);
            String fields = switch (op) {
                case "ranknorm" -> "values by offset ties";
                case "sumz" -> "p weight sample-size by log-input";
                case "pcor" -> "values method by";
                case "lassosum2" -> "ld delta nlambda lambda-min-ratio dfmax maxiter tol";
                case "multinom-adjust" -> "across";
                case "multinom" -> "adjust control reference maxiter";
                case "mice" -> "rscript seed iterations imputations donors timeout-seconds";
                case "mediation" -> "adjust sims seed control treat";
                case "car" -> "outcome add adjust";
                case "clustimpute" -> "rscript seed clusters iterations timeout-seconds";
                case "nbclust" -> "rscript seed max-clusters timeout-seconds";
                case "factoextra" -> "rscript timeout-seconds";
                case "mclust-java" -> "seed assignments";
                case "mclust" -> "rscript seed timeout-seconds";
                case "gxeprs" -> "rscript seed family iterations timeout-seconds";
                case "genpwr" -> "";
                case "winnerscurse" -> "rscript seed timeout-seconds";
                case "he", "greml-ldms" -> "grms outcome adjust";
                case "mph-original" -> "grms outcome adjust binary release start iterations tolerance vectors seed threads timeout-seconds";
                case "regions" -> "polygons scale";
                case "nb-counts" -> "reference adjust";
                case "vqtl" -> "outcome genotype adjust by id";
                case "pair-meta" -> "effect se id by";
                case "mr-pca" -> "ld";
                case "balance" -> "id target values";
                case "dominance" -> "";
                case "forest" -> "pool";
                case "simplem" -> "quant";
                case "eigenmt-adjust" -> "";
                case "eigenmt" -> "window variance";
                case "adc-duplicates" -> "source missing uds mds";
                case "king-cohorts" -> "source roster prefer-group review king report timeout";
                case "unrelated" -> "roster degree threshold max-states";
                case "ptdt" -> "child mother father by id";
                case "ptdt-summary" -> "mean se n";
                case "auc-se" -> "auc positive negative";
                case "compare" -> "outcome add adjust family";
                case "brain-coloc" -> "source qtl-n gwas-n cases controls";
                case "joint-leads" -> "source ld samples fits rscript library timeout";
                case "genetic-parallel" -> "method sampling covariance replicates percentile seed audit rscript timeout";
                case "binomial" -> "source";
                case "mr-replication" -> "source map signals";
                case "siri" -> "gtf length anchor read lib";
                case "retention-qtl" -> "source samples measure indels genotypes covariates";
                case "maxentscan" -> "fasta models format";
                case "homlof-discovery" -> "profile population carriers targets step compare-groups seed replicates match-replicates";
                case "population-frequency" -> "profile panels build max-af relation";
                case "genotype-compare" -> "source index scores bin-size top-wt top-carriers";
                case "fisher-table" -> "max-work";
                case "fisher" -> "counts";
                default -> throw new IllegalArgumentException("Unknown statistical operation " + op);
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of(("input out "+fields).split(" ")));
            return VariantScoreAnalysis.execute("study-stats",op,opts,out,err,(dir,manifest,warnings) -> {
                var pin = input(opts,"input");
                manifest.put("input_sha256",pin.sha256());
                if (op.equals("brain-coloc")) StudyBrainColoc.run(pin,dir,opts,manifest,warnings);
                else if (op.equals("joint-leads")) StudyJointLeads.run(pin,dir,opts,manifest,warnings);
                else if (op.equals("genetic-parallel")) StudyGeneticParallel.run(pin.path(),dir,opts,manifest,warnings);
                else if (op.equals("binomial")) StudyBinomial.run(pin,dir,opts,manifest,warnings);
                else if (op.equals("siri")) SiriCli.run(pin,dir,opts,manifest,warnings);
                else if (op.equals("retention-qtl")) RetentionQtlCli.run(pin,dir,opts,manifest,warnings);
                else if (op.equals("maxentscan")) MaxEntScanCli.run(pin,dir,opts,manifest,warnings);
                else if (op.equals("mr-replication")) StudyMrReplication.run(pin,dir,opts,manifest,warnings);
                else if (op.equals("homlof-discovery")) HomLofDiscovery.run(pin,dir,opts,manifest,warnings);
                else if (op.equals("population-frequency")) PopulationFrequency.run(pin,dir,opts,manifest,warnings);
                else if (op.equals("genotype-compare")) GenotypeComparison.run(pin,dir,opts,manifest,warnings);
                else if (op.equals("fisher-table")) StudyFisherTables.run(pin.path(),dir,opts,manifest,warnings);
                else if (op.equals("eigenmt-adjust")) StudyEigenMt.adjust(pin.path(),dir,manifest,warnings);
                else if (op.equals("eigenmt")) StudyEigenMt.run(pin.path(),dir,opts,manifest);
                else if (op.equals("adc-duplicates")) StudyAdcDuplicates.run(pin.path(),dir,opts,manifest,warnings);
                else if (op.equals("king-cohorts")) StudyKingCohorts.run(pin.path(),dir,opts,manifest,warnings);
                else if (op.equals("unrelated")) StudyUnrelated.run(pin.path(),dir,opts,manifest,warnings);
                else if (Set.of("he","greml-ldms","mph-original").contains(op))
                    StudyHeritability.run(op,pin.path(),dir,opts,manifest,warnings);
                else if (op.equals("lassosum2")) StudyLassosum2.run(pin.path(),dir,opts,manifest,warnings);
                else if (op.equals("multinom-adjust")) StudyMultinom.adjust(pin.path(),dir,opts,manifest,warnings);
                else if (op.equals("multinom")) StudyMultinom.run(pin.path(),dir,opts,manifest,warnings);
                else if (op.equals("mice")) StudyMice.run(pin.path(),dir,opts,manifest,warnings);
                else if (op.equals("mediation")) StudyMediation.run(pin.path(),dir,opts,manifest,warnings);
                else if (op.equals("car")) {
                    var nested=new HashMap<>(opts);
                    nested.put("nested-f","true");
                    var t=StudyStatsTable.read(pin.path(),nested,"compare");
                    manifest.put("rows",t.rows());
                    StudyStatsModels.compare(t,dir,warnings);
                }
                else if (Set.of("clustimpute","nbclust","factoextra","mclust","gxeprs").contains(op))
                    StudyEvidenceR.run(op,pin.path(),dir,opts,manifest,warnings);
                else if (op.equals("mclust-java")) StudyMclust.run(pin.path(),dir,opts,manifest,warnings);
                else if (op.equals("genpwr")) StudyGenpwr.run(pin.path(),dir,manifest,warnings);
                else if (op.equals("winnerscurse")) StudyWinnersCurse.run(pin.path(),dir,opts,manifest,warnings);
                else if (op.equals("regions")) StudyRegions.run(pin.path(),dir,opts,manifest,warnings);
                else if (op.equals("nb-counts")) StudyRegionCounts.run(pin.path(),dir,opts,manifest);
                else if (op.equals("mr-pca")) StudyMrPca.run(pin.path(),dir,opts,manifest,warnings);
                else if (op.equals("balance")) StudyBalance.run(pin.path(),dir,opts,manifest,warnings);
                else if (op.equals("dominance")) StudyDominance.run(pin.path(),dir,manifest,warnings);
                else if (op.equals("forest")) StudyForest.run(pin.path(),dir,opts,manifest,warnings);
                else if (op.equals("simplem")) StudyStatsMatrix.effective(pin.path(),dir,opts,warnings);
                else {
                    var t = StudyStatsTable.read(pin.path(),opts,op);
                    manifest.put("rows",t.rows());
                    manifest.put("strata",t.groups().size());
                    switch (op) {
                        case "vqtl" -> StudyVariance.run(t,dir,warnings);
                        case "pair-meta" -> StudyPairMeta.run(t,dir,warnings);
                        case "pcor" -> StudyStatsMatrix.partial(t,dir,warnings);
                        case "compare" -> StudyStatsModels.compare(t,dir,warnings);
                        default -> StudyStatsTests.calculate(op,t,dir,warnings);
                    }
                }
                pin.check();
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See study-stats --help.");
            return 2;
        }
    }
}
