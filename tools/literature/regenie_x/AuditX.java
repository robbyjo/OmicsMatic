/* SPDX-License-Identifier: GPL-3.0-or-later */
import java.io.BufferedReader;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import org.jlinalg.genetics.RegenieX;

/** Compare published X lead regions with the packaged coordinate implementation. */
class AuditX {
    public static void main(String[] args) throws Exception {
        var in = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.UTF_8));
        String line;
        while ((line = in.readLine()) != null) {
            String[] fields = line.split("\t", -1);
            if (fields.length != 2) throw new IllegalArgumentException("Expected lead and position");
            System.out.println(fields[0] + "\t" + RegenieX.region(args[0], Integer.parseInt(fields[1])));
        }
    }
}
