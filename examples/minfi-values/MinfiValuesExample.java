import org.jlinalg.omics.methylation.MinfiValues;
import org.jlinalg.omics.methylation.MinfiValues.BetaOptions;
import org.jlinalg.omics.methylation.MinfiValues.Value;

/** Already prepared intensities: this example performs no IDAT preprocessing. */
public class MinfiValuesExample {
    public static void main(String[] args) {
        Value methylated = Value.of(100), unmethylated = Value.of(300);
        BetaOptions illumina = BetaOptions.illumina(0);
        System.out.println("beta=" + MinfiValues.beta(methylated, unmethylated, illumina).token());
        System.out.println("raw_M=" + MinfiValues.methylM(methylated, unmethylated).token());
        System.out.println("beta_derived_M=" + MinfiValues.betaM(methylated, unmethylated, illumina).token());
        System.out.println("original_overflow=" + MinfiValues.inverseLogit2(Value.of(1024)).token());
    }
}
