/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Base64;
import java.util.BitSet;
import java.util.Set;
import java.util.zip.DataFormatException;
import java.util.zip.Inflater;
import javax.xml.XMLConstants;
import javax.xml.stream.XMLInputFactory;
import javax.xml.stream.XMLStreamConstants;
import javax.xml.stream.XMLStreamException;
import javax.xml.stream.XMLStreamReader;

/** Streaming centroid MS2 reader for human mzML 1.1 exports with a native scan= identifier. */
final class HumanMzml {
    private static final String NS = "http://psi.hupo.org/ms/mzml";
    private static final int MAX_PEAKS = 1_000_000;
    private static final int MAX_ENCODED = 16 * 1024 * 1024;
    private static final int MAX_SCAN = 100_000_000;

    @FunctionalInterface
    interface Sink {
        void accept(int scan, double[] mz, double[] intensity) throws IOException;
    }

    private final XMLStreamReader xml;
    private final BitSet seen = new BitSet();
    private final Set<Integer> wanted;
    private final Sink sink;
    private int scan;

    private HumanMzml(XMLStreamReader xml, Set<Integer> wanted, Sink sink) {
        this.xml = xml;
        this.wanted = wanted;
        this.sink = sink;
    }

    /** Deliver requested spectra in file order. The caller checks for missing scans after the read. */
    static void read(Path path, Set<Integer> wanted, Sink sink) throws IOException {
        var factory = XMLInputFactory.newDefaultFactory();
        factory.setProperty(XMLInputFactory.IS_NAMESPACE_AWARE, true);
        factory.setProperty(XMLInputFactory.IS_COALESCING, false);
        factory.setProperty(XMLInputFactory.SUPPORT_DTD, false);
        factory.setProperty(XMLInputFactory.IS_SUPPORTING_EXTERNAL_ENTITIES, false);
        factory.setProperty(XMLConstants.ACCESS_EXTERNAL_DTD, "");
        factory.setXMLResolver((publicId, systemId, base, namespace) -> {
            throw new XMLStreamException("External XML resources are disabled");
        });
        try (var in = new BufferedInputStream(Files.newInputStream(path))) {
            var xml = factory.createXMLStreamReader(in);
            try {
                new HumanMzml(xml, wanted, sink).document();
            } finally {
                xml.close();
            }
        } catch (XMLStreamException ex) {
            throw new IOException("Invalid mzML XML. Check the document structure and encoding.", ex);
        }
    }

    private IOException error(String message) {
        return new IOException("mzML" + (scan == 0 ? "" : " scan=" + scan) + ". " + message);
    }

    private int next() throws XMLStreamException, IOException {
        int event = xml.next();
        if (event == XMLStreamConstants.DTD || event == XMLStreamConstants.ENTITY_REFERENCE)
            throw error("DTD and entity references are disabled");
        if (event == XMLStreamConstants.START_ELEMENT && !NS.equals(xml.getNamespaceURI()))
            throw error("Expected the mzML namespace");
        return event;
    }

    /** Advance from the previous child end to the next child start, or consume the parent end. */
    private boolean child() throws XMLStreamException, IOException {
        while (xml.hasNext()) {
            switch (next()) {
                case XMLStreamConstants.START_ELEMENT -> { return true; }
                case XMLStreamConstants.END_ELEMENT, XMLStreamConstants.END_DOCUMENT -> { return false; }
                case XMLStreamConstants.CHARACTERS, XMLStreamConstants.CDATA -> {
                    if (!xml.isWhiteSpace()) throw error("Unexpected text outside a data element");
                }
                default -> { }
            }
        }
        return false;
    }

    private void skip() throws XMLStreamException, IOException {
        int depth = 1;
        while (depth > 0) {
            switch (next()) {
                case XMLStreamConstants.START_ELEMENT -> {
                    if (++depth > 128) throw error("Excessive XML nesting");
                }
                case XMLStreamConstants.END_ELEMENT -> depth--;
                default -> { }
            }
        }
    }

    private String attribute(String field) throws IOException {
        String value = xml.getAttributeValue(null, field);
        if (value == null || value.isBlank()) throw error("Missing " + field);
        return value;
    }

    private int integer(String value, String field, int max) throws IOException {
        int n = 0;
        if (value.isEmpty()) throw error("Missing " + field);
        for (int i = 0; i < value.length(); i++) {
            int digit = value.charAt(i) - '0';
            if (digit < 0 || digit > 9 || n > max / 10 || n == max / 10 && digit > max % 10)
                throw error("Invalid or excessive " + field);
            n = n * 10 + digit;
        }
        return n;
    }

    private void document() throws XMLStreamException, IOException {
        if (!child()) throw error("Empty file");
        boolean indexed = xml.getLocalName().equals("indexedmzML");
        if (indexed && !child()) throw error("Empty indexedmzML");
        if (!xml.getLocalName().equals("mzML")) throw error("Expected mzML");
        boolean run = false;
        while (child()) {
            if (xml.getLocalName().equals("run")) {
                if (run) throw error("Expected one run");
                run = true;
                run();
            } else skip();
        }
        if (!run) throw error("Missing run");
        if (indexed) while (child()) {
            switch (xml.getLocalName()) {
                case "indexList", "indexListOffset", "fileChecksum" -> skip();
                default -> throw error("Invalid indexedmzML contents");
            }
        }
        if (child()) throw error("Trailing XML");
    }

    private void run() throws XMLStreamException, IOException {
        boolean found = false;
        while (child()) {
            if (!xml.getLocalName().equals("spectrumList")) {
                skip();
                continue;
            }
            if (found) throw error("Duplicate spectrumList");
            found = true;
            int count = integer(attribute("count"), "spectrum count", MAX_SCAN);
            int index = 0;
            while (child()) {
                if (!xml.getLocalName().equals("spectrum") || index >= count)
                    throw error("Unexpected spectrumList entry");
                if (xml.getAttributeValue(null, "index") != null && integer(attribute("index"), "index", MAX_SCAN) != index)
                    throw error("Nonconsecutive spectrum index");
                spectrum();
                index++;
            }
            if (index != count) throw error("Spectrum count mismatch");
        }
        if (!found) throw error("Missing spectrumList");
    }

    private void spectrum() throws IOException, XMLStreamException {
        for (String token : attribute("id").split("\\s+")) {
            if (!token.startsWith("scan=")) continue;
            if (scan != 0) throw error("Repeated native scan key");
            scan = integer(token.substring(5), "scan", MAX_SCAN);
            if (scan == 0) throw error("Expected a positive scan number");
        }
        if (scan == 0) throw error("Missing native scan= identifier");
        if (seen.get(scan)) throw error("Duplicate scan");
        seen.set(scan);
        String length = attribute("defaultArrayLength");
        int level = 0;
        String representation = null;
        double[][] peaks = null;
        boolean list = false;
        while (child()) {
            if (list) throw error("Unexpected data following binaryDataArrayList");
            switch (xml.getLocalName()) {
                case "cvParam" -> {
                    String accession = attribute("accession");
                    if (accession.equals("MS:1000511")) {
                        if (level != 0) throw error("Duplicate MS level");
                        level = integer(attribute("value"), "MS level", Integer.MAX_VALUE);
                        if (level == 0) throw error("Expected a positive MS level");
                    } else if (accession.equals("MS:1000127") || accession.equals("MS:1000128")) {
                        if (representation != null) throw error("Conflicting or duplicate spectrum type");
                        representation = accession;
                    }
                    if (child()) throw error("Nested cvParam");
                }
                case "binaryDataArrayList" -> {
                    list = true;
                    if (level == 2 && wanted.contains(scan)) {
                        if (!"MS:1000127".equals(representation))
                            throw error("Supply a centroided MS2 spectrum");
                        peaks = arrays(integer(length, "peak count", MAX_PEAKS));
                    } else skip();
                }
                case "scanList", "precursorList", "productList", "userParam" -> skip();
                default -> throw error("Unsupported spectrum child. Supply inline CV parameters");
            }
        }
        if (level == 0) throw error("Missing MS level");
        if (level == 2 && wanted.contains(scan)) {
            if (peaks == null) throw error("Missing MS2 arrays");
            sink.accept(scan, peaks[0], peaks[1]);
        }
        scan = 0;
    }

    private double[][] arrays(int count) throws IOException, XMLStreamException {
        if (integer(attribute("count"), "array count", Integer.MAX_VALUE) != 2)
            throw error("Require only m/z and intensity arrays");
        double[][] peaks = new double[2][];
        while (child()) {
            if (!xml.getLocalName().equals("binaryDataArray")) throw error("Expected binaryDataArray");
            int encoded = integer(attribute("encodedLength"), "encodedLength", MAX_ENCODED);
            if (xml.getAttributeValue(null, "arrayLength") != null
                    && integer(attribute("arrayLength"), "arrayLength", MAX_PEAKS) != count)
                throw error("Array length differs from defaultArrayLength");
            int slot = -1, width = 0;
            Boolean compressed = null;
            boolean binary = false;
            while (child()) {
                if (binary) throw error("Unexpected data after binary");
                if (xml.getLocalName().equals("binary")) {
                    if (slot < 0 || width == 0 || compressed == null)
                        throw error("Missing array type, precision or compression");
                    if (peaks[slot] != null) throw error("Duplicate array");
                    peaks[slot] = decode(encoded, count, width, compressed, slot == 0);
                    binary = true;
                    continue;
                }
                if (!xml.getLocalName().equals("cvParam")) throw error("Expected inline array CV terms");
                String id = attribute("accession");
                switch (id) {
                    case "MS:1000514", "MS:1000515" -> {
                        if (slot != -1) throw error("Conflicting or duplicate array type");
                        slot = id.equals("MS:1000514") ? 0 : 1;
                    }
                    case "MS:1000521", "MS:1000523" -> {
                        if (width != 0) throw error("Conflicting or duplicate precision");
                        width = id.equals("MS:1000521") ? 4 : 8;
                    }
                    case "MS:1000574", "MS:1000576" -> {
                        if (compressed != null) throw error("Conflicting or duplicate compression");
                        compressed = id.equals("MS:1000574");
                    }
                    default -> throw error("Unsupported array CV term. Use 32/64-bit floats and zlib or no compression");
                }
                if (child()) throw error("Nested array cvParam");
            }
            if (!binary) throw error("Missing binary payload");
        }
        if (peaks[0] == null || peaks[1] == null) throw error("Missing m/z or intensity array");
        return peaks;
    }

    private double[] decode(int encoded, int count, int width, boolean compressed, boolean mass)
            throws IOException, XMLStreamException {
        int bytes = count * width;
        if (encoded % 4 != 0 || !compressed && encoded != 4 * ((bytes + 2) / 3))
            throw error("Inconsistent encodedLength");
        byte[] text = new byte[encoded];
        int pos = 0;
        payload:
        while (true) {
            switch (next()) {
                case XMLStreamConstants.CHARACTERS, XMLStreamConstants.CDATA, XMLStreamConstants.SPACE -> {
                    char[] chars = xml.getTextCharacters();
                    int start = xml.getTextStart();
                    int end = start + xml.getTextLength();
                    for (int i = start; i < end; i++) {
                        char c = chars[i];
                        if (c == ' ' || c == '\t' || c == '\r' || c == '\n') continue;
                        if (pos == encoded || c > 127) throw error("Invalid Base64 payload or encodedLength");
                        text[pos++] = (byte) c;
                    }
                }
                case XMLStreamConstants.END_ELEMENT -> { break payload; }
                default -> throw error("Unexpected markup in binary payload");
            }
        }
        if (pos != encoded) throw error("Incorrect encodedLength");
        byte[] raw;
        try {
            raw = Base64.getDecoder().decode(text);
        } catch (IllegalArgumentException ex) {
            throw error("Malformed Base64");
        }
        if (compressed) raw = inflate(raw, bytes);
        if (raw.length != bytes) throw error("Binary array length mismatch");
        ByteBuffer data = ByteBuffer.wrap(raw).order(ByteOrder.LITTLE_ENDIAN);
        double[] values = new double[count];
        for (int i = 0; i < count; i++) {
            double value = width == 4 ? data.getFloat() : data.getDouble();
            if (!Double.isFinite(value) || (mass ? value <= 0 : value < 0))
                throw error(mass ? "Invalid m/z" : "Invalid intensity");
            values[i] = value;
        }
        return values;
    }

    private byte[] inflate(byte[] data, int expected) throws IOException {
        var z = new Inflater();
        try {
            z.setInput(data);
            // One spare byte makes excess output distinguishable from an exact fill.
            byte[] raw = new byte[expected + 1];
            int size = 0;
            while (!z.finished()) {
                int n = z.inflate(raw, size, raw.length - size);
                size += n;
                if (size > expected || n == 0 && !z.finished()) throw error("Invalid or oversized zlib stream");
            }
            if (size != expected || z.getRemaining() != 0) throw error("Wrong zlib length or trailing bytes");
            return java.util.Arrays.copyOf(raw, expected);
        } catch (DataFormatException ex) {
            throw error("Corrupt zlib stream");
        } finally {
            z.end();
        }
    }
}
