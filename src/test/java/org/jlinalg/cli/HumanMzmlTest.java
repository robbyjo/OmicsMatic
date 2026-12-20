/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Base64;
import java.util.Set;
import java.util.zip.DeflaterOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class HumanMzmlTest {
    @TempDir Path temp;
    private static final String NS = "http://psi.hupo.org/ms/mzml";
    private static final double[] MASS = {414.25, 99.5, 99.5};
    private static final double[] INTENSITY = {0, 1.125, 105.5};

    private static String cv(int id) {
        return "<cvParam cvRef=\"MS\" accession=\"MS:" + id + "\"/>";
    }

    private static byte[] binary(boolean narrow, boolean zip, double... values) throws IOException {
        var b = ByteBuffer.allocate((narrow ? 4 : 8) * values.length).order(ByteOrder.LITTLE_ENDIAN);
        for (double v : values) {
            if (narrow) b.putFloat((float) v);
            else b.putDouble(v);
        }
        if (!zip) return b.array();
        var data = new ByteArrayOutputStream();
        try (var deflater = new DeflaterOutputStream(data)) {
            deflater.write(b.array());
        }
        return data.toByteArray();
    }

    private static String array(boolean mass, boolean narrow, boolean zip, byte[] data) {
        String encoded = Base64.getEncoder().encodeToString(data);
        int split = encoded.length() / 2;
        return "<binaryDataArray encodedLength=\"" + encoded.length() + "\">"
                + cv(mass ? 1000514 : 1000515) + cv(narrow ? 1000521 : 1000523)
                + cv(zip ? 1000574 : 1000576) + "<binary>" + encoded.substring(0, split)
                + "\n\t" + encoded.substring(split) + "</binary></binaryDataArray>";
    }

    private static String arrays(boolean narrow, boolean zip) throws IOException {
        // Reversed array order, mixed precision and compression in one spectrum.
        return array(false, !narrow, !zip, binary(!narrow, !zip, INTENSITY))
                + array(true, narrow, zip, binary(narrow, zip, MASS));
    }

    private static String spectrum(int id, int level, String arrays) {
        return "<spectrum id=\"controllerType=0 controllerNumber=1 scan=" + id + "\" defaultArrayLength=\"3\">"
                + "<cvParam accession=\"MS:1000511\" value=\"" + level + "\"/>" + cv(1000127)
                + "<precursorList count=\"1\"><precursor spectrumRef=\"scan=1\"/></precursorList>"
                + "<binaryDataArrayList count=\"2\">" + arrays + "</binaryDataArrayList></spectrum>";
    }

    private static String doc(String... spectra) {
        return "<mzML xmlns=\"" + NS + "\" version=\"1.1.0\"><run><spectrumList count=\""
                + spectra.length + "\">" + String.join("", spectra) + "</spectrumList></run></mzML>";
    }

    private Path file(String xml) throws IOException {
        return Files.writeString(temp.resolve("control.mzML"), xml);
    }

    private void checkFailure(String xml) throws IOException {
        Path input = file(xml);
        assertThrows(IOException.class, () -> HumanMzml.read(input, Set.of(12), (scan, mz, intensity) -> { }));
    }

    @Test void mixedPrecisionAndCompressionPreserveEveryPeak() throws IOException {
        String xml = doc(spectrum(3, 2, arrays(false, false)), spectrum(6, 2, arrays(false, true)),
                spectrum(8, 2, arrays(true, true)), spectrum(2, 2, arrays(true, false)));
        var seen = new ArrayList<Integer>();
        HumanMzml.read(file(xml), Set.of(2, 3, 6, 8), (id, mz, intensities) -> {
            assertArrayEquals(MASS, mz, 0);
            assertArrayEquals(INTENSITY, intensities, 0);
            seen.add(id);
        });
        assertEquals(java.util.List.of(3, 6, 8, 2), seen);
    }

    @Test void indexedFilePrefiltersByLevelAndRequestedNativeId() throws IOException {
        String xml = "<indexedmzML xmlns=\"" + NS + "\">" +
                doc(spectrum(9, 1, cv(1002312)), spectrum(10, 2, cv(1002312)), spectrum(12, 2, arrays(true, true)))
                + "<indexList count=\"0\"/><indexListOffset>40</indexListOffset><fileChecksum>test</fileChecksum></indexedmzML>";
        var seen = new ArrayList<Integer>();
        Set<Integer> wanted = Set.of(9, 12, 14);
        HumanMzml.read(file(xml), wanted, (id, mz, intensity) -> seen.add(id));
        assertEquals(java.util.List.of(12), seen);
        assertEquals(Set.of(9, 12, 14), wanted);
        HumanMzml.read(file(xml), Set.of(), (id, mz, intensity) -> fail("No scans requested"));
    }

    @Test void exactScanTokenAndUniquenessAcrossTheWholeRun() throws IOException {
        String row = spectrum(12, 2, arrays(false, true));
        checkFailure(doc(row, row));
        checkFailure(doc(row, spectrum(12, 1, "")));
        for (String wrong : new String[]{"prescan=12", "scan=12x", "scan=12 scan=12", "scan=", "scan=0",
                "scan=100000001", "scan=999999999999999999999"}) {
            checkFailure(doc(row.replace("scan=12", wrong)));
        }
        checkFailure(doc(row).replace("spectrumList count=\"1\"", "spectrumList count=\"2\""));
        checkFailure(doc(row.replace("<spectrum ", "<spectrum index=\"4\" ")));
    }

    @Test void onlyExplicitCentroidMs2WithInlineEncodingIsAccepted() throws IOException {
        String xml = doc(spectrum(12, 2, arrays(false, false)));
        checkFailure(xml.replace(cv(1000127), ""));
        checkFailure(xml.replace(cv(1000127), cv(1000128)));
        checkFailure(xml.replace(cv(1000127), cv(1000128) + cv(1000127)));
        checkFailure(xml.replace(cv(1000127), cv(1000127) + "<cvParam accession=\"MS:1000511\" value=\"2\"/>"));
        checkFailure(xml.replace(cv(1000514), cv(1000515)));
        checkFailure(xml.replace(cv(1000523), cv(1000522)));
        checkFailure(xml.replace(cv(1000523), cv(1000523) + cv(1000521)));
        checkFailure(xml.replace(cv(1000574), cv(1002312)));
        checkFailure(xml.replace(cv(1000576), cv(1000576) + cv(1000574)));
        checkFailure(xml.replace(cv(1000574), ""));
        checkFailure(xml.replace("ArrayList count=\"2\"", "ArrayList count=\"3\""));
        checkFailure(xml.replace("<binaryDataArray ", "<binaryDataArray arrayLength=\"4\" "));
    }

    @Test void invalidPayloadLengthLimitsAndBase64() throws IOException {
        String xml = doc(spectrum(12, 2, arrays(false, false)));
        checkFailure(xml.replace("defaultArrayLength=\"3\"", "defaultArrayLength=\"1000001\""));
        checkFailure(xml.replaceFirst("encodedLength=\"[0-9]+\"", "encodedLength=\"16777217\""));
        checkFailure(xml.replaceFirst("encodedLength=\"[0-9]+\"", "encodedLength=\"4\""));
        checkFailure(xml.replaceFirst("<binary>.", "<binary>!"));
        checkFailure(xml.replaceFirst("<binary>", "<binary><bad/>"));
        checkFailure(xml.replaceFirst("<binary>....", "<binary>"));
        checkFailure(xml.replaceFirst("<binary>", "<binary>QUJD"));
    }

    @Test void requireExactlyOneCompleteZlibStreamAndExpectedOutputSize() throws IOException {
        byte[] valid = binary(false, true, MASS);
        String intensity = array(false, true, false, binary(true, false, INTENSITY));
        byte[][] bad = {Arrays.copyOf(valid, valid.length - 1), Arrays.copyOf(valid, valid.length + 1),
                binary(false, true, 1, 2), binary(false, true, 1, 2, 3, 4), new byte[]{1, 2, 3, 4}};
        for (byte[] data : bad) checkFailure(doc(spectrum(12, 2, intensity + array(true, false, true, data))));
    }

    @Test void rejectInvalidNumbersAndPreserveZeroLengthSpectra() throws IOException {
        for (double v : new double[]{Double.NaN, Double.POSITIVE_INFINITY, -0.5}) {
            for (boolean mass : new boolean[]{false, true}) {
                String bad = array(mass, false, true, binary(false, true, 1, 2, v));
                String other = array(!mass, true, false, binary(true, false, 1, 2, 3));
                checkFailure(doc(spectrum(12, 2, bad + other)));
            }
        }
        String data = array(true, false, true, binary(false, true)) + array(false, true, false, new byte[0]);
        String empty = doc(spectrum(12, 2, data)).replace("defaultArrayLength=\"3\"", "defaultArrayLength=\"0\"");
        var sizes = new ArrayList<Integer>();
        HumanMzml.read(file(empty), Set.of(12), (id, mz, intensity) -> sizes.add(mz.length + intensity.length));
        assertEquals(java.util.List.of(0), sizes);
    }

    @Test void namespacesDtdAndMalformedDocuments() throws IOException {
        String xml = doc(spectrum(12, 2, arrays(false, true)));
        checkFailure(xml.replace(NS, "urn:unsafe"));
        checkFailure(xml.replace("<binary>", "<binary xmlns=\"urn:other\">"));
        checkFailure("<!DOCTYPE mzML [<!ENTITY x 'value'>]>" + xml);
        checkFailure("<!DOCTYPE mzML SYSTEM \"file:///invalid.dtd\">" + xml);
        checkFailure(xml.substring(0, xml.length() - 2));
        checkFailure(xml + xml);
        checkFailure("<mzML xmlns=\"" + NS + "\"/>");
        String prefixed = xml.replace("<spectrum ", "<m:spectrum xmlns:m=\"" + NS + "\" ")
                .replace("</spectrum>", "</m:spectrum>");
        var seen = new ArrayList<Integer>();
        HumanMzml.read(file(prefixed), Set.of(12), (id, mz, intensity) -> seen.add(id));
        assertEquals(java.util.List.of(12), seen);
    }

    @Test void propagateSinkFailureToCaller() throws IOException {
        Path input = file(doc(spectrum(12, 2, arrays(true, false))));
        IOException error = new IOException("stop reading");
        IOException actual = assertThrows(IOException.class,
                () -> HumanMzml.read(input, Set.of(12), (scan, mass, intensity) -> { throw error; }));
        assertSame(error, actual);
    }
}
