/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;

/** Packed A, C, G, T words in Jellyfish order. No whole-reference string or substring per window. */
final class JellyfishWords {
    private JellyfishWords() {}

    static int code(char base) {
        return switch (base) {
            case 'A','a' -> 0;
            case 'C','c' -> 1;
            case 'G','g' -> 2;
            case 'T','t' -> 3;
            default -> -1;
        };
    }

    static long encode(String sequence) {
        if (sequence.isEmpty() || sequence.length()>31) throw new IllegalArgumentException("Use 1 to 31 bases.");
        long key = 0;
        for (int i=0; i<sequence.length(); i++) {
            int value = code(sequence.charAt(i));
            if (value<0) throw new IllegalArgumentException("Ambiguous word.");
            key = (key<<2) | value;
        }
        return key;
    }

    static String decode(long key, int k) {
        char[] bases = new char[k];
        for (int i=k-1; i>=0; i--) {
            bases[i] = "ACGT".charAt((int)(key&3));
            key >>>= 2;
        }
        return new String(bases);
    }

    static long reverseComplement(long key, int k) {
        long reverse = 0;
        for (int j=0; j<k; j++) {
            reverse = (reverse<<2) | ((~key)&3);
            key >>>= 2;
        }
        return reverse;
    }

    interface Visitor {
        default void start(String id) throws IOException {}
        void base(char base) throws IOException;
        default void end() throws IOException {}
        default void carriageReturn() {}
    }

    interface Window {
        void accept(String id, long start, long canonical) throws IOException;
    }

    record Summary(long sequences, long bases, long ambiguous, long crlfLines) {}

    static Summary windows(Path path, int k, Window action) throws IOException {
        if (k<1 || k>31) throw new IllegalArgumentException("Expected k between 1 and 31.");
        long mask = (1L<<(2*k))-1;
        int shift = 2*k-2;
        return read(path,new Visitor() {
            private String id;
            private long forward, reverse, offset;
            private int length;
            @Override public void start(String name) {
                id = name;
                offset = 0;
                reset();
            }
            private void reset() {
                length = 0;
                forward = reverse = 0;
            }
            @Override public void carriageReturn() { reset(); }
            @Override public void base(char base) throws IOException {
                int symbol = code(base);
                offset++;
                if (symbol<0) {
                    reset();
                    return;
                }
                forward = ((forward<<2) | symbol) & mask;
                reverse = (reverse>>>2) | ((long)(3-symbol)<<shift);
                if (length<k) length++;
                if (length==k) action.accept(id,offset-k,Math.min(forward,reverse));
            }
        });
    }

    private static InputStream open(Path file) throws IOException {
        var stream = new BufferedInputStream(Files.newInputStream(file));
        try {
            stream.mark(2);
            boolean compressed = stream.read()==31 && stream.read()==139;
            stream.reset();
            return compressed ? new GZIPInputStream(stream,65536) : stream;
        } catch (IOException e) {
            stream.close();
            throw e;
        }
    }

    /** Read ASCII FASTA. Jellyfish 2.2.10 strips LF but treats CR as a window break. */
    static Summary read(Path path, Visitor visitor) throws IOException {
        Set<String> ids = new HashSet<>();
        StringBuilder token = new StringBuilder();
        long bases=0, ambiguous=0, crlf=0, line=1, lastStart=0;
        boolean header=false, first=true, haveRecord=false, description=false, cr=false;
        byte[] chunk = new byte[65536];
        try (InputStream stream = open(path)) {
            int n;
            while ((n=stream.read(chunk))!=-1) {
                for (int i=0;i<n;i++) {
                    char c = (char)(chunk[i]&255);
                    if (cr && c!='\n') throw new IOException("Expected LF after CR at line "+line+".");
                    if (c=='\r') {
                        cr = true;
                        if (!header) {
                            crlf++;
                            visitor.carriageReturn();
                        }
                        continue;
                    }
                    if (c=='\n') {
                        if (header) {
                            String id=token.toString();
                            if (id.isEmpty() || !ids.add(id))
                                throw new IOException("Missing or duplicate FASTA identifier at line "+line+".");
                            visitor.start(id);
                            header=false;
                            haveRecord=true;
                            lastStart=bases;
                        }
                        first=true;
                        cr=false;
                        line++;
                        continue;
                    }
                    if (first && c=='>') {
                        if (haveRecord) {
                            if (bases==lastStart) throw new IOException("Empty FASTA record before line "+line+".");
                            visitor.end();
                        }
                        header=true;
                        token.setLength(0);
                        description=false;
                    } else if (header) {
                        if (c==' ' || c=='\t') description=true;
                        if (!description) {
                            if (c<33 || c>126 || token.length()>=4096) throw new IOException("Invalid FASTA identifier at line "+line+".");
                            token.append(c);
                        }
                    } else {
                        if (!haveRecord) throw new IOException("Expected > and an identifier at line "+line+".");
                        if (c>='a' && c<='z') c-=32;
                        if (code(c)<0) {
                            if ("NRYKMSWBDHV".indexOf(c)<0)
                                throw new IOException("Non-IUPAC base or whitespace at FASTA line "+line+".");
                            ambiguous++;
                        }
                        visitor.base(c);
                        bases++;
                    }
                    first=false;
                }
            }
        }
        if (cr || header || !haveRecord || lastStart==bases) throw new IOException("Incomplete or empty FASTA record.");
        visitor.end();
        return new Summary(ids.size(),bases,ambiguous,crlf);
    }
}
