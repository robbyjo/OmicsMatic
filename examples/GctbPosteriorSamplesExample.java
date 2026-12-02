import java.nio.file.Path;
import org.jlinalg.gwas.GctbPosteriorSamples;

/** Read original saved samples; does not run GCTB, prove completion or infer SNP IDs. */
public final class GctbPosteriorSamplesExample {
    public static void main(String[] args) throws Exception {
        if (args.length != 4)
            throw new IllegalArgumentException("Usage: GctbPosteriorSamplesExample STREAM.bin CHAIN BURNIN THIN");
        // Configure complete-population capacities for your own inputs, never a truncated prefix.
        var limits = new GctbPosteriorSamples.Limits(64L * 1024 * 1024, 100_000_000, 5_000_000, 100_000);
        var result = GctbPosteriorSamples.read(Path.of(args[0]), Integer.parseInt(args[1]),
                Integer.parseInt(args[2]), Integer.parseInt(args[3]), limits);
        float[] sd = result.standardDeviations();
        System.out.println("column\tmean\tsquared_mean\tnonzero_probability\tsd\treconstructed_last_sample");
        for (int i = 0; i < result.columns(); i++)
            System.out.println((i + 1) + "\t" + result.mean()[i] + "\t" + result.squaredMean()[i]
                    + "\t" + result.nonzeroProbability()[i] + "\t" + sd[i] + "\t" + result.lastSample()[i]);
        System.err.println("Read every stored record; dense zero signs and SNP IDs are absent from this stream. "
                + "This alone does not establish original chain completion, fitted-model accuracy or an author recipe.");
    }
}
