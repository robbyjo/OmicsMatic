/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;

/** Apply the packaged classifier to published summary statistics without sharing individual data. */
public final class Readv2PublishedResults {
    public static void main(String[] args) throws Exception {
        try (BufferedReader input = Files.newBufferedReader(Path.of(args[0]));
             PrintWriter output = new PrintWriter(Files.newBufferedWriter(Path.of(args[1])))) {
            output.println("row\trelationship\tzUp\tzDown\tsubtype\tkinship\tinterval");
            input.readLine();
            for (String line; (line = input.readLine()) != null;) {
                String[] cols = line.split("\t");
                var call = Readv2Subtype.classifySummary(Double.parseDouble(cols[1]), Double.parseDouble(cols[2]),
                        Double.parseDouble(cols[3]), Double.parseDouble(cols[4]), false);
                output.println(String.join("\t", cols[0], call.relationship(), call.zUp(), call.zDown(),
                        call.subtype(), Double.toString(call.kinship()), call.interval()));
            }
        }
    }
}
