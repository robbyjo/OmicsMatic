/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;

/** Stage ungapped assembly FASTA and index the first token of each header, as used in delta files. */
final class MummerFasta {
    private MummerFasta() {}

    private final Map<String, Long> lengths = new LinkedHashMap<>();
    private final StringBuilder id = new StringBuilder();
    private String contig;
    private long bases;
    private long line = 1;
    private boolean atStart = true;
    private boolean header;
    private boolean description;

    static Map<String, Long> stage(Path source, Path dest) throws IOException {
        boolean created = false;
        try (var raw = new BufferedInputStream(Files.newInputStream(source))) {
            raw.mark(2);
            boolean gzip = raw.read() == 0x1f && raw.read() == 0x8b;
            raw.reset();
            try (var reader = new InputStreamReader(gzip ? new GZIPInputStream(raw) : raw,
                         StandardCharsets.UTF_8.newDecoder());
                 var writer = Files.newBufferedWriter(dest, StandardOpenOption.CREATE_NEW)) {
                created = true;
                return new MummerFasta().copy(reader, writer);
            }
        } catch (IOException ex) {
            if (created) {
                try {
                    Files.deleteIfExists(dest);
                } catch (IOException cleanup) {
                    ex.addSuppressed(cleanup);
                }
            }
            throw ex;
        }
    }

    // Unwrapped chromosome sequences can span hundreds of megabytes. Never buffer a full line.
    private Map<String, Long> copy(Reader in, Writer out) throws IOException {
        char[] block = new char[65536];
        boolean cr = false;
        for (int n; (n = in.read(block)) != -1;) {
            int offset = 0;
            for (int i = 0; i < n; i++) {
                char c = block[i];
                if (cr && c != '\n') throw error("Expected LF after CR");
                cr = c == '\r';
                if (cr) {
                    out.write(block, offset, i - offset);
                    offset = i + 1;
                } else if (c == '\n') {
                    endLine();
                } else {
                    accept(c);
                }
            }
            out.write(block, offset, n - offset);
        }
        if (cr) throw error("Expected LF after CR");
        if (!atStart) {
            endLine();
            out.write('\n');
        }
        finishContig();
        if (lengths.isEmpty()) throw error("No contigs");
        return Collections.unmodifiableMap(lengths);
    }

    private void accept(char c) throws IOException {
        if (atStart) {
            atStart = false;
            header = c == '>';
            if (header) {
                finishContig();
                description = false;
                return;
            }
            if (contig == null) throw error("Expected a FASTA header starting with >");
        }
        if (header) {
            if (c == ' ' || c == '\t') {
                if (id.isEmpty()) throw error("Missing identifier immediately after >");
                description = true;
            } else if (Character.isISOControl(c) || c == '\u2028' || c == '\u2029') {
                throw error("Control or line separator in header");
            } else if (!description) {
                if (c == '>' || c > '~') throw error("Expected a printable ASCII contig identifier");
                id.append(c);
            }
        } else {
            if ("ACGTRYSWKMBDHVNacgtryswkmbdhvn".indexOf(c) < 0)
                throw error("Expected ungapped IUPAC DNA without spaces");
            bases++;
        }
    }

    private void endLine() throws IOException {
        if (atStart) throw error("Empty FASTA line");
        if (header) {
            if (id.isEmpty()) throw error("Missing contig identifier");
            contig = id.toString();
            if (lengths.containsKey(contig)) throw error("Duplicate contig identifier " + contig);
            id.setLength(0);
            bases = 0;
        }
        line++;
        atStart = true;
    }

    private void finishContig() throws IOException {
        if (contig == null) return;
        if (bases == 0) throw error("No sequence for " + contig);
        lengths.put(contig, bases);
    }

    private IOException error(String reason) {
        return new IOException("Assembly FASTA line " + line + ". " + reason);
    }
}
