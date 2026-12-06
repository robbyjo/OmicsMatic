/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.zip.GZIPInputStream;

/** Reads one multiline FASTA/FASTQ record at a time, including gzip/BGZF inputs. */
final class YakSequences {
    private YakSequences() {}
    interface Visitor { void accept(String name, String sequence) throws IOException; }

    static void read(Path path, Visitor visitor) throws IOException {
        try (var raw = new BufferedInputStream(Files.newInputStream(path))) {
            raw.mark(2);
            boolean gzip = raw.read() == 31 && raw.read() == 139;
            raw.reset();
            InputStream data = gzip ? new GZIPInputStream(raw, 65536) : raw;
            try (var in = new BufferedReader(new InputStreamReader(data, StandardCharsets.ISO_8859_1), 65536)) {
                String header = in.readLine();
                while (header != null) {
                    if (header.isEmpty()) { header = in.readLine(); continue; }
                    char format = header.charAt(0);
                    if (format != '>' && format != '@') throw new IOException("Expected a FASTA or FASTQ record in " + path);
                    int stop = 1;
                    while (stop < header.length() && !Character.isWhitespace(header.charAt(stop))) stop++;
                    if (stop == 1) throw new IOException("Empty FASTA/FASTQ record identifier in " + path);
                    String name = header.substring(1, stop);
                    var sequence = new StringBuilder();
                    String line;
                    while ((line = in.readLine()) != null) {
                        if (format == '@' ? line.startsWith("+") : line.startsWith(">") || line.startsWith("@")) break;
                        sequence.append(line);
                    }
                    if (format == '@') {
                        if (line == null) throw new IOException("Missing FASTQ quality separator for " + name);
                        int quality = 0;
                        do {
                            line = in.readLine();
                            if (line == null) throw new IOException("Truncated FASTQ qualities for " + name);
                            quality = Math.addExact(quality, line.length());
                        } while (quality < sequence.length());
                        if (quality != sequence.length()) throw new IOException("FASTQ quality length differs for " + name);
                        line = in.readLine();
                    }
                    visitor.accept(name, sequence.toString());
                    header = line;
                }
            }
        }
    }
}
