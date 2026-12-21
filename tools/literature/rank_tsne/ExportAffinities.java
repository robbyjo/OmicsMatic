/* SPDX-License-Identifier: GPL-3.0-or-later */
import java.io.*;
import java.nio.file.*;
import org.jlinalg.embedding.Tsne;

/** Evaluate Java joint probabilities on the panel selected independently in R. */
class ExportAffinities {
    public static void main(String[] args) throws IOException {
        double[][] observations = new double[506][400];
        try (var in = new DataInputStream(new BufferedInputStream(Files.newInputStream(Path.of(args[0]))))) {
            for (var row : observations)
                for (int j = 0; j < row.length; j++) row[j] = in.readDouble();
            if (in.read() != -1) throw new IOException("Unexpected matrix dimensions");
        }
        try (var out = new DataOutputStream(new BufferedOutputStream(
                Files.newOutputStream(Path.of(args[1]), StandardOpenOption.CREATE_NEW)))) {
            for (var metric : new Tsne.Metric[]{Tsne.Metric.SPEARMAN, Tsne.Metric.SPEARMAN_CHORD})
                for (var row : Tsne.jointProbabilities(observations,10,metric))
                    for (double value : row) out.writeDouble(value);
        }
    }
}
