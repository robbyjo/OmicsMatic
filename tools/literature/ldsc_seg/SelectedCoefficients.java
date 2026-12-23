/* SPDX-License-Identifier: GPL-3.0-or-later */
import java.io.BufferedReader;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import org.jlinalg.xwas.LdscSegRegression;

/** Check reported lead coefficients only. No complete multiplicity family is available. */
class SelectedCoefficients {
    public static void main(String[] args) throws Exception {
        var rows = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.UTF_8));
        String line;
        while ((line = rows.readLine()) != null) {
            String[] fields = line.split("\t", -1);
            if (fields.length != 3) throw new IllegalArgumentException("Expected source row, coefficient and SE");
            var t = LdscSegRegression.test(fields[0], Double.parseDouble(fields[1]), Double.parseDouble(fields[2]));
            System.out.println(t.name() + "\t" + t.z() + "\t" + t.p());
        }
    }
}
