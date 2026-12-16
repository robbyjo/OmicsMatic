/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.jlinalg.mrpresso.MrPressoRandom;

/** Quantitative traits from the P076 chromosome-score workflow, downstream of HAPGEN2. */
final class Hapgen2Traits {
    private Hapgen2Traits() {}

    static final String HELP = """
            hapgen2 traits --scores PATH_LIST --h2 H --out NEW
              Choose --seed R_INTEGER, --rng-state R_STATE_FILE or --normal-draws FID_IID_Z_TABLE.
              List one PLINK chromosome score table per line, in summation order. Relative paths are
              resolved from the list. All files must begin with FID IID and have identical sample order.
              The default selects the sixth field as in P076. Use --score-column NAME to select by name.
              The genetic component is 100 times the sum of chromosome scores. H must be in (0,1].
              --valid-n 10000 --test-n 10000 reserve the first two blocks. Remaining samples train.
              --trait-name SCORE1_AVG sets the phenotype header in valid.tsv, test.tsv and train.tsv.
              traits.tsv records genetic and residual components. Seeded runs write rng-state.tsv
              for exact continuation of the R Mersenne-Twister/Inversion normal stream.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length <= 1 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("scores", "h2", "out", "seed", "rng-state", "normal-draws",
                           "score-column", "valid-n", "test-n", "trait-name"));
            return VariantScoreAnalysis.execute("hapgen2", "traits", options, out, err,
                    (dir, manifest, warnings) -> generate(options, dir, manifest, warnings));
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See hapgen2 traits --help.");
            return 2;
        }
    }

    private record Id(String fid, String iid) {}
    private static class Subject {
        final Id id;
        double score;
        Subject(Id id) { this.id = id; }
    }

    private static double number(String text, String where) throws IOException {
        try {
            double value = Double.parseDouble(text);
            if (Double.isFinite(value)) return value;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Expected a finite number in " + where + ", found " + text);
    }

    private static String[] header(BufferedReader reader, Path source) throws IOException {
        String line = reader.readLine();
        if (line == null) throw new IOException("Empty table " + source);
        String[] names = line.strip().split("\\s+");
        if (names.length < 3 || !(names[0].equals("#FID") || names[0].equals("FID")) || !names[1].equals("IID"))
            throw new IOException("Expected FID IID as the first two columns of " + source);
        return names;
    }

    private static void addScores(Path file, String requested, List<Subject> subjects, boolean first) throws IOException {
        Set<Id> ids = first ? new HashSet<>() : null;
        try (BufferedReader reader = FollowupSupport.textReader(file)) {
            String[] names = header(reader, file);
            int column = requested == null ? 5 : Arrays.asList(names).indexOf(requested);
            if (column < 2 || column >= names.length || (requested != null && Arrays.asList(names).lastIndexOf(requested) != column))
                throw new IOException("Expected one numeric score column " + (requested == null ? "in the sixth field" : requested) + " in " + file);
            int row = 0;
            String line;
            while ((line = reader.readLine()) != null) {
                String[] fields = line.strip().split("\\s+");
                if (fields.length != names.length) throw new IOException("Unexpected field count in " + file + " at data row " + (row + 1));
                Id id = new Id(fields[0], fields[1]);
                if (first) {
                    if (!ids.add(id)) throw new IOException("Duplicate sample " + id + " in " + file);
                    subjects.add(new Subject(id));
                } else if (row >= subjects.size() || !subjects.get(row).id.equals(id)) {
                    throw new IOException("Different FID/IID or sample order in " + file + " at data row " + (row + 1));
                }
                subjects.get(row).score += number(fields[column], file + " for " + id);
                row++;
            }
            if (row < 2 || row != subjects.size()) throw new IOException("Expected the same two or more samples in every score table, found " + row + " in " + file);
        }
    }

    private static double[] readDraws(Path file, List<Subject> subjects) throws IOException {
        double[] draws = new double[subjects.size()];
        try (BufferedReader reader = FollowupSupport.textReader(file)) {
            String[] fields = header(reader, file);
            if (fields.length != 3 || !fields[2].equals("Z")) throw new IOException("Draws must have exactly FID IID Z columns");
            for (int i = 0; i < draws.length; i++) {
                String line = reader.readLine();
                if (line == null) throw new IOException("Missing standard-normal draw for " + subjects.get(i).id);
                fields = line.strip().split("\\s+");
                if (fields.length != 3 || !new Id(fields[0], fields[1]).equals(subjects.get(i).id))
                    throw new IOException("Normal-draw sample mismatch at row " + (i + 1));
                draws[i] = number(fields[2], file + " at draw " + (i + 1));
            }
            if (reader.readLine() != null) throw new IOException("Extra normal-draw rows in " + file);
        }
        return draws;
    }

    private static MrPressoRandom generator(Map<String,String> options) throws IOException {
        if (options.containsKey("seed"))
            return new MrPressoRandom(Integer.parseInt(options.get("seed")), MrPressoRandom.Sampling.REJECTION);
        if (!options.containsKey("rng-state")) return null;
        String[] words = Files.readString(Path.of(options.get("rng-state"))).strip().split("\\s+");
        int[] state = Arrays.stream(words).mapToInt(Integer::parseInt).toArray();
        return new MrPressoRandom(state);
    }

    private static void generate(Map<String,String> options, Path dir, Map<String,Object> manifest,
                                 List<String> warnings) throws IOException {
        double h2 = number(FollowupSupport.required(options, "h2"), "--h2");
        if (h2 <= 0 || h2 > 1) throw new IOException("Supply an h2 greater than zero and at most one");
        int valid = FollowupSupport.integer(options, "valid-n", 10000, 0, Integer.MAX_VALUE);
        int test = FollowupSupport.integer(options, "test-n", 10000, 0, Integer.MAX_VALUE);
        String trait = options.getOrDefault("trait-name", "SCORE1_AVG");
        if (trait.isBlank() || trait.chars().anyMatch(Character::isWhitespace) || Set.of("FID", "IID").contains(trait))
            throw new IOException("Give --trait-name a unique single-column label");
        if (Set.of("seed", "rng-state", "normal-draws").stream().filter(options::containsKey).count() != 1)
            throw new IOException("Choose exactly one of --seed, --rng-state and --normal-draws");
        Path list = Path.of(FollowupSupport.required(options, "scores")).toAbsolutePath().normalize();
        var samples = new ArrayList<Subject>();
        var inputs = new LinkedHashMap<String,String>();
        for (String name : Files.readAllLines(list)) {
            if (name.isBlank()) continue;
            Path file = list.getParent().resolve(name.strip()).toRealPath();
            if (inputs.containsKey(file.toString())) throw new IOException("Repeat score file in manifest: " + file);
            addScores(file, options.get("score-column"), samples, inputs.isEmpty());
            inputs.put(file.toString(), FollowupSupport.hash(file));
        }
        if (samples.isEmpty()) throw new IOException("Empty chromosome score list " + list);
        if ((long) valid + test >= samples.size()) throw new IOException("Reserve at least one training sample; set --valid-n and --test-n for this cohort");
        double[] genetic = samples.stream().mapToDouble(s -> 100.0 * s.score).toArray();
        double mean = Arrays.stream(genetic).average().orElseThrow();
        double sum = 0, correction = 0;
        for (double value : genetic) {
            double difference = value - mean;
            sum += difference * difference;
            correction += difference;
        }
        double variance = (sum - correction * correction / genetic.length) / (genetic.length - 1);
        double noiseVariance = variance * (1.0 - h2) / h2;
        if (!(variance >= 0 && Double.isFinite(variance) && Double.isFinite(noiseVariance)))
            throw new IOException("Genetic score sum or variance exceeds finite precision. Check the input score scale");
        if (variance == 0) warnings.add("All genetic scores are constant. Residual variance is zero and the realized heritability is undefined. Check the score inputs before association testing.");

        MrPressoRandom rng = generator(options);
        double[] draws = null;
        if (options.containsKey("normal-draws")) {
            Path file = Path.of(options.get("normal-draws"));
            draws = readDraws(file, samples);
            manifest.put("normal_draws_sha256", FollowupSupport.hash(file));
        }
        if (options.containsKey("rng-state"))
            manifest.put("initial_rng_state_sha256", FollowupSupport.hash(Path.of(options.get("rng-state"))));
        double sd = Math.sqrt(noiseVariance);
        try (var all = VariantScoreAnalysis.output(dir, "traits.tsv", "FID", "IID", "split", "genetic", "residual", "phenotype");
             var validation = VariantScoreAnalysis.output(dir, "valid.tsv", "FID", "IID", trait);
             var testing = VariantScoreAnalysis.output(dir, "test.tsv", "FID", "IID", trait);
             var training = VariantScoreAnalysis.output(dir, "train.tsv", "FID", "IID", trait)) {
            for (int i = 0; i < genetic.length; i++) {
                Id id = samples.get(i).id;
                double noise = rng == null ? draws[i] * sd : rng.normal(0, sd);
                double phenotype = genetic[i] + noise;
                if (!Double.isFinite(phenotype)) throw new IOException("Nonfinite phenotype for " + id);
                String split;
                VariantScoreAnalysis.TableWriter target;
                if (i < valid) { split = "valid"; target = validation; }
                else if (i < valid + test) { split = "test"; target = testing; }
                else { split = "train"; target = training; }
                target.printRecord(id.fid(), id.iid(), phenotype);
                all.printRecord(id.fid(), id.iid(), split, genetic[i], noise, phenotype);
            }
        }
        if (rng != null)
            Files.write(dir.resolve("rng-state.tsv"), Arrays.stream(rng.state()).mapToObj(Integer::toString).toList());
        manifest.put("chromosome_score_sha256_in_order", inputs);
        manifest.put("sample_count", samples.size());
        manifest.put("split_sizes_valid_test_train", List.of(valid, test, samples.size() - valid - test));
        manifest.put("requested_heritability", h2);
        manifest.put("genetic_sample_variance", variance);
        manifest.put("residual_variance", noiseVariance);
        manifest.put("normal_generator", rng == null ? "supplied standard-normal innovations" : "R Mersenne-Twister/Inversion");
    }
}
