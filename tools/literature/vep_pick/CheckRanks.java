/* SPDX-License-Identifier: GPL-3.0-or-later */
import java.io.BufferedReader;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import org.jlinalg.genetics.VepPickOrder;

/** Stream the published consequence labels through the packaged rank function. */
final class CheckRanks {
    public static void main(String[] args) throws Exception {
        var api = new VepPickOrder(87,null);
        var in = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.UTF_8));
        for (String line; (line = in.readLine()) != null;)
            System.out.println(api.rank(line));
    }
}
