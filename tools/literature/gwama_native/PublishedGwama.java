/* SPDX-License-Identifier: GPL-3.0-or-later */
import java.io.*;
import java.nio.charset.StandardCharsets;
import org.jlinalg.meta.GwamaMath;

/** Apply the packaged selection rules and association tail to published summaries only. */
public class PublishedGwama {
    public static void main(String[] args) throws IOException {
        try (var reader = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.UTF_8));
             var writer = new PrintWriter(new BufferedWriter(new OutputStreamWriter(System.out, StandardCharsets.UTF_8)))) {
            for (String line; (line = reader.readLine()) != null;) {
                String[] f = line.split("\t",-1);
                if (f[0].equals("selection")) {
                    boolean retain = GwamaMath.retainP074(Double.parseDouble(f[1]),Integer.parseInt(f[2]));
                    boolean select = GwamaMath.randomSensitivityP074(Double.parseDouble(f[3]));
                    writer.println(retain + "\t" + (retain && select));
                } else if (f[0].equals("tail")) {
                    // One already pooled estimate. No study-specific estimates or tau are inferred.
                    var value = GwamaMath.fit(new double[]{Double.parseDouble(f[1])},
                            new double[]{Double.parseDouble(f[2])}, GwamaMath.Model.FIXED_EFFECT);
                    writer.println(value.negativeLog10P());
                } else throw new IOException("Unknown comparison");
            }
        }
    }
}
