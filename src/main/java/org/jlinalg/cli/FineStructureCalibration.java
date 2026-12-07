/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/** Regional method-of-moments calibration from ChromoPainter's original regional summaries. */
final class FineStructureCalibration {
    private record Table(List<String> donors, Map<String,double[]> rows) {}
    private record Moments(double[] sums, double[] squares) {}
    private record Calibration(double factor, long terms, boolean symmetric) {}

    private static Table read(Path path) throws IOException {
        try (var input = Files.newBufferedReader(path)) {
            String header = input.readLine();
            if (header == null) throw new IOException("Empty regional table " + path);
            String[] fields = header.strip().split("\\s+");
            if (fields.length < 3 || !fields[1].equals("num.regions"))
                throw new IOException("Expected recipient, num.regions and donor columns in " + path);
            var donors = List.copyOf(Arrays.asList(fields).subList(2,fields.length));
            if (new HashSet<>(donors).size() != donors.size()) throw new IOException("Duplicate donor in " + path);
            var rows = new LinkedHashMap<String,double[]>();
            for (String line; (line=input.readLine()) != null;) {
                if (line.isBlank()) continue;
                String[] values = line.strip().split("\\s+");
                if (values.length != fields.length) throw new IOException("Ragged regional table " + path);
                double[] row = new double[values.length-1];
                for (int i=0; i<row.length; i++) {
                    row[i] = Double.parseDouble(values[i+1]);
                    if (!Double.isFinite(row[i]) || row[i]<0) throw new IOException("Invalid regional moment in " + path);
                }
                if (row[0] != Math.rint(row[0])) throw new IOException("Region count must be integral in " + path);
                if (rows.putIfAbsent(values[0],row) != null) throw new IOException("Duplicate recipient in " + path);
            }
            if (rows.isEmpty()) throw new IOException("Regional table has no recipients in " + path);
            return new Table(donors,rows);
        }
    }

    private static void accumulate(Table counts, Table squares, Map<String,Moments> total) throws IOException {
        if (!counts.donors.equals(squares.donors) || !counts.rows.keySet().equals(squares.rows.keySet()))
            throw new IOException("Paired regional tables disagree on their donors or recipients");
        for (var entry : counts.rows.entrySet()) {
            var sum = entry.getValue();
            var square = squares.rows.get(entry.getKey());
            if (sum[0] != square[0]) throw new IOException("Paired regional tables disagree on the number of regions");
            var merged = total.computeIfAbsent(entry.getKey(), name -> new Moments(new double[sum.length],new double[sum.length]));
            for (int j=0; j<sum.length; j++) {
                merged.sums[j] += sum[j];
                merged.squares[j] += square[j];
            }
        }
    }

    private static Calibration estimate(List<String> donors, Map<String,Moments> total) throws IOException {
        boolean symmetric = donors.size() == total.size();
        if (symmetric && !total.keySet().containsAll(donors))
            throw new IOException("Square calibration requires the same labeled recipients and donors for reciprocal pairs");
        var recipients = symmetric ? donors : new ArrayList<>(total.keySet());
        double[][] empirical = new double[recipients.size()][donors.size()];
        double[][] theoretical = new double[recipients.size()][donors.size()];
        for (int i=0; i<recipients.size(); i++) {
            var row = total.get(recipients.get(i));
            double regions = row.sums[0];
            double mass = 0;
            for (int k=1; k<row.sums.length; k++) mass += row.sums[k];
            if (regions <= 1 || mass == 0) continue;
            for (int j=0; j<donors.size(); j++) {
                double s = row.sums[j+1];
                empirical[i][j] = (row.squares[j+1] - s * s / regions) / (regions-1);
                theoretical[i][j] = s * (1 - s / mass) / regions;
                if (!Double.isFinite(empirical[i][j]) || !Double.isFinite(theoretical[i][j]))
                    throw new IOException("Nonfinite variance in regional summaries");
            }
        }
        double sum = 0;
        long terms = 0;
        for (int i=0; i<recipients.size(); i++) {
            for (int j=0; j<donors.size(); j++) {
                double observed = empirical[i][j];
                double expected = theoretical[i][j];
                if (symmetric) {
                    observed += empirical[j][i];
                    expected += theoretical[j][i];
                }
                if (expected > 1e-5) {
                    sum += 2 * observed / expected;
                    terms++;
                }
            }
        }
        double factor = sum / terms;
        if (!Double.isFinite(factor) || factor <= 0)
            throw new IOException("No positive calibration factor. Supply the raw regional tables from a painting with sufficient independent regions");
        return new Calibration(factor,terms,symmetric);
    }

    static void calculate(Map<String,String> options, Path stage, Map<String,Object> manifest) throws IOException {
        Path list = Path.of(FollowupSupport.required(options,"paintings")).toAbsolutePath().normalize();
        var hashes = new LinkedHashMap<Path,String>();
        hashes.put(list,FollowupSupport.hash(list));
        var total = new LinkedHashMap<String,Moments>();
        List<String> donors = null;
        int paintings = 0;
        for (String line : Files.readAllLines(list)) {
            String name = line.strip();
            if (name.isEmpty() || name.startsWith("#")) continue;
            Path root = list.getParent().resolve(name).normalize();
            Path counts = Path.of(root + ".regionchunkcounts.out");
            Path squares = Path.of(root + ".regionsquaredchunkcounts.out");
            if (hashes.containsKey(counts)) throw new IOException("Duplicate painting prefix " + name);
            hashes.put(counts,FollowupSupport.hash(counts));
            hashes.put(squares,FollowupSupport.hash(squares));
            Table table = read(counts);
            if (donors != null && !donors.equals(table.donors)) throw new IOException("Inconsistent donor columns across paintings");
            donors = table.donors;
            accumulate(table,read(squares),total);
            paintings++;
        }
        if (donors == null) throw new IOException("The painting list is empty");
        var result = estimate(donors,total);
        for (var entry : hashes.entrySet())
            if (!entry.getValue().equals(FollowupSupport.hash(entry.getKey()))) throw new IOException("Input changed during calibration " + entry.getKey());
        var summary = Map.of("c_factor",result.factor,"eligible_cells",result.terms,"symmetrized",result.symmetric,
            "recipients",total.size(),"donors",donors.size(),"painting_prefixes",paintings);
        manifest.put("input_sha256",hashes);
        manifest.put("native_summary",summary);
        Files.writeString(stage.resolve("results.tsv"),"c_factor\teligible_cells\tsymmetrized\n" +
                result.factor + "\t" + result.terms + "\t" + result.symmetric + "\n");
        Files.writeString(stage.resolve("summary.json"),new Gson().toJson(summary)+"\n");
    }

    private FineStructureCalibration() {}
}
