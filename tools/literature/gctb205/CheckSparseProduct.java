import java.nio.file.Files;
import java.nio.file.Path;
import org.jlinalg.gwas.GctbSparseLd;

/** Compare R times the 16 tutorial coefficients with every independent simulated marginal effect. */
class CheckSparseProduct {
    public static void main(String[] args) throws Exception {
        if (args.length != 2) throw new IllegalArgumentException("Supply the chr22 LD prefix and p140_control.py summary");
        var reference = GctbSparseLd.readInfo(Path.of(args[0]+".info"));
        int count = reference.variants().size();
        if (count != 16734) throw new IllegalArgumentException("Expected the complete original chromosome 22 reference");
        double[] coefficients = new double[count];
        for (int k=1; k<=16; k++) coefficients[k*count/17] = (k%2==0 ? 1 : -1)*(0.035+k%3*0.006);
        double[] product = GctbSparseLd.multiply(reference,Path.of(args[0]+".bin"),coefficients);
        double maximum = 0;
        try (var input = Files.newBufferedReader(Path.of(args[1]))) {
            if (!"SNP A1 A2 freq b se p N".equals(input.readLine())) throw new IllegalArgumentException("Summary header differs");
            for (int i=0; i<count; i++) {
                String[] s = input.readLine().split(" ");
                if (!s[0].equals(reference.variants().get(i).id())) throw new IllegalArgumentException("Wrong SNP at row "+i);
                double af = Double.parseDouble(s[3]);
                double marginal = Double.parseDouble(s[4])*Math.sqrt(2*af*(1-af));
                double delta = Math.abs(product[i]-marginal);
                if (!(delta <= 1e-12)) throw new IllegalArgumentException("Marginal effect mismatch for "+s[0]);
                maximum = Math.max(maximum,delta);
            }
            if (input.readLine()!=null) throw new IllegalArgumentException("Extra summary rows");
        }
        System.out.printf(java.util.Locale.ROOT,"{\"variants\":%d,\"ld_entries\":%d,\"maximum_absolute_error\":%.17g}%n",
                count,reference.entries(),maximum);
    }
}
