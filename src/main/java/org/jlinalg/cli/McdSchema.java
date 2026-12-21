/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import javax.xml.XMLConstants;
import javax.xml.stream.*;

/** Metadata and byte ranges for rectangular, float32 Fluidigm MCD 2.0 acquisitions. */
final class McdSchema {
    private static final String NS="http://www.fluidigm.com/IMC/MCDSchema_V2_0.xsd";
    private static final byte[] OPEN="<MCDSchema".getBytes(StandardCharsets.UTF_16LE);
    private static final byte[] CLOSE="</MCDSchema>".getBytes(StandardCharsets.UTF_16LE);
    private static final int MAX_TAIL=16*1024*1024;
    private static final Pattern ISOTOPE=Pattern.compile("([A-Z][a-z]?)\\(([1-9][0-9]*)\\)");
    private static final List<String> XYZ=List.of("X","Y","Z");

    record Acquisition(int id,int slide,int roi,int width,int height,long start,long end,
                       double pitchX,double pitchY,List<ImcPrepareCli.Channel> channels) {}

    private record Span(long start,long end) {}
    private final long footer;
    private final List<Span> spans=new ArrayList<>();
    private final Set<Integer> slides=new HashSet<>(),channelIds=new HashSet<>();
    private final Map<Integer,Integer> panoramas=new HashMap<>(),rois=new HashMap<>();
    private final Map<Integer,Fields> acquisitions=new LinkedHashMap<>();
    private final Map<Integer,Map<Integer,Fields>> channels=new HashMap<>();

    private McdSchema(long footer) { this.footer=footer; }

    // The final schema can start on either byte alignment and be followed by MCDPublic.
    // Never fall back to an older schema if an appended acquisition was interrupted.
    static List<Acquisition> read(Path path) throws IOException {
        try (var file=new RandomAccessFile(path.toFile(),"r")) {
            long length=file.length();
            byte[] tail=new byte[(int)Math.min(length,MAX_TAIL)];
            file.seek(length-tail.length);
            file.readFully(tail);
            int start=tail.length-OPEN.length;
            while (start>=0 && !matches(tail,start,OPEN)) start--;
            if (start<0) throw new IOException("No MCDSchema in the last 16 MiB of the file");
            int end=start+OPEN.length;
            while (end<=tail.length-CLOSE.length && !matches(tail,end,CLOSE)) end+=2;
            if (end>tail.length-CLOSE.length) throw new IOException("Incomplete final MCDSchema footer");
            var schema=new McdSchema(length-tail.length+start);
            var bytes=new ByteArrayInputStream(tail,start,end+CLOSE.length-start);
            schema.parse(new InputStreamReader(bytes,StandardCharsets.UTF_16LE.newDecoder()));
            return schema.validate();
        } catch (XMLStreamException ex) {
            throw new IOException("Malformed MCDSchema XML. Check the file and UTF-16LE encoding",ex);
        } catch (ArithmeticException ex) {
            throw new IOException("MCD acquisition byte count overflow",ex);
        }
    }

    private static boolean matches(byte[] bytes,int at,byte[] key) {
        return bytes[at]==key[0] && Arrays.equals(bytes,at,at+key.length,key,0,key.length);
    }

    private static String element(XMLStreamReader xml) throws IOException {
        if (!NS.equals(xml.getNamespaceURI()))
            throw new IOException("Expected the Fluidigm MCDSchema_V2_0.xsd namespace");
        return xml.getLocalName();
    }

    // The data set is a flat sequence of records, each containing scalar fields.
    private void parse(Reader input) throws XMLStreamException,IOException {
        var factory=XMLInputFactory.newDefaultFactory();
        factory.setProperty(XMLInputFactory.SUPPORT_DTD,false);
        factory.setProperty(XMLInputFactory.IS_SUPPORTING_EXTERNAL_ENTITIES,false);
        factory.setProperty(XMLConstants.ACCESS_EXTERNAL_DTD,"");
        var xml=factory.createXMLStreamReader(input);
        try {
            if (xml.nextTag()!=XMLStreamConstants.START_ELEMENT || !element(xml).equals("MCDSchema"))
                throw new IOException("Expected MCDSchema root");
            int count=0;
            while (xml.nextTag()==XMLStreamConstants.START_ELEMENT) {
                if (++count>65536) throw new IOException("Too many MCD metadata records");
                String type=element(xml);
                Map<String,String> values=new HashMap<>();
                while (xml.nextTag()==XMLStreamConstants.START_ELEMENT) {
                    String name=element(xml);
                    if (values.size()>=128) throw new IOException("Too many MCD fields in "+type);
                    if (values.put(name,xml.getElementText())!=null)
                        throw new IOException("Duplicate MCD field "+type+"."+name);
                }
                add(type,new Fields(values));
            }
            if (xml.next()!=XMLStreamConstants.END_DOCUMENT)
                throw new IOException("Incomplete MCDSchema document");
        } finally {
            xml.close();
        }
    }

    private record Fields(Map<String,String> values) {
        String get(String name) throws IOException {
            String text=values.get(name);
            if (text==null || text.isBlank()) throw new IOException("Missing MCD field "+name);
            return text;
        }
        long offset(String name) throws IOException {
            try {
                long value=Long.parseLong(get(name).strip());
                if (value>=0) return value;
            } catch (NumberFormatException ignored) {}
            throw new IOException("Expected a nonnegative integer for MCD "+name);
        }
        int integer(String name) throws IOException {
            long value=offset(name);
            if (value>Integer.MAX_VALUE) throw new IOException("MCD "+name+" exceeds integer range");
            return (int)value;
        }
        double pitch(String axis) throws IOException {
            String name="AblationDistanceBetweenShots"+axis;
            try {
                double value=Double.parseDouble(get(name).strip());
                if (Double.isFinite(value) && value>0) return value;
            } catch (NumberFormatException ignored) {}
            throw new IOException("Expected a finite positive MCD "+name);
        }
    }

    private void add(String type,Fields f) throws IOException {
        switch (type) {
            case "Slide" -> {
                if (!slides.add(f.integer("ID"))) throw new IOException("Duplicate MCD slide ID");
                image(f,"Image");
            }
            case "Panorama" -> {
                if (panoramas.put(f.integer("ID"),f.integer("SlideID"))!=null)
                    throw new IOException("Duplicate MCD panorama ID");
                image(f,"Image");
            }
            case "AcquisitionROI" -> {
                if (rois.put(f.integer("ID"),f.integer("PanoramaID"))!=null)
                    throw new IOException("Duplicate MCD ROI ID");
            }
            case "Acquisition" -> {
                if (acquisitions.put(f.integer("ID"),f)!=null)
                    throw new IOException("Duplicate MCD acquisition ID");
                image(f,"BeforeAblationImage");
                image(f,"AfterAblationImage");
            }
            case "AcquisitionChannel" -> {
                if (!channelIds.add(f.integer("ID"))) throw new IOException("Duplicate MCD channel ID");
                var ordered=channels.computeIfAbsent(f.integer("AcquisitionID"),key->new HashMap<>());
                if (ordered.put(f.integer("OrderNumber"),f)!=null)
                    throw new IOException("Duplicate MCD channel OrderNumber");
            }
        }
    }

    private void image(Fields f,String prefix) throws IOException {
        String a=prefix+"StartOffset",b=prefix+"EndOffset";
        if (!f.values.containsKey(a) && !f.values.containsKey(b)) return;
        long start=f.offset(a),end=f.offset(b);
        if (start!=0 || end!=0) span(start,end);
    }

    private void span(long start,long end) throws IOException {
        if (start>=end || end>footer)
            throw new IOException("Invalid MCD byte range or overlap with metadata");
        spans.add(new Span(start,end));
    }

    private int slide(int roi) throws IOException {
        if (!rois.containsKey(roi)) throw new IOException("Unknown MCD acquisition ROI "+roi);
        Integer id=panoramas.get(rois.get(roi));
        if (id!=null) return id;
        throw new IOException("Cannot determine the MCD slide for ROI "+roi);
    }

    private List<ImcPrepareCli.Channel> measurements(int id) throws IOException {
        var ordered=channels.get(id);
        if (ordered==null || ordered.size()<=3)
            throw new IOException("Expected X, Y, Z and measurement channels for acquisition "+id);
        Set<String> tags=new HashSet<>();
        List<ImcPrepareCli.Channel> result=new ArrayList<>();
        for (int i=0;i<ordered.size();i++) {
            Fields f=ordered.get(i);
            if (f==null) throw new IOException("MCD channel OrderNumber must be consecutive from zero");
            String name=f.get("ChannelName");
            if (i<3) {
                if (!name.equals(XYZ.get(i))) throw new IOException("Expected MCD channels X, Y, Z first");
                continue;
            }
            var isotope=ISOTOPE.matcher(name);
            if (!isotope.matches()) throw new IOException("Expected MCD isotope channel names such as Ag(107)");
            String tag=isotope.group(1)+isotope.group(2);
            if (!tags.add(tag)) throw new IOException("Duplicate MCD isotope "+tag);
            String label=f.get("ChannelLabel");
            if (label.chars().anyMatch(Character::isISOControl))
                throw new IOException("Control character in MCD channel label");
            try {
                result.add(new ImcPrepareCli.Channel(label,tag,Integer.parseInt(isotope.group(2))));
            } catch (NumberFormatException ex) {
                throw new IOException("MCD isotope mass exceeds integer range",ex);
            }
        }
        return List.copyOf(result);
    }

    private List<Acquisition> validate() throws IOException {
        if (acquisitions.isEmpty()) throw new IOException("No MCD acquisitions");
        if (slides.isEmpty() || !slides.containsAll(panoramas.values()))
            throw new IOException("Missing or unknown MCD slide");
        if (!acquisitions.keySet().containsAll(channels.keySet()))
            throw new IOException("Unknown MCD acquisition referenced by channel");
        List<Acquisition> result=new ArrayList<>();
        for (var entry:acquisitions.entrySet()) {
            int id=entry.getKey();
            Fields f=entry.getValue();
            if (!f.get("SegmentDataFormat").equals("Float") || f.integer("ValueBytes")!=4)
                throw new IOException("Expected MCD SegmentDataFormat Float with ValueBytes 4");
            int roi=f.integer("AcquisitionROIID"),width=f.integer("MaxX"),height=f.integer("MaxY");
            if (width==0 || height==0) throw new IOException("Expected positive MCD dimensions");
            long start=f.offset("DataStartOffset"),end=f.offset("DataEndOffset");
            span(start,end);
            var measured=measurements(id);
            long bytes=Math.multiplyExact((long)width*height,4L*(3+measured.size()));
            if (end-start!=bytes) throw new IOException("Wrong MCD data length for acquisition "+id);
            result.add(new Acquisition(id,slide(roi),roi,width,height,start,end,
                                       f.pitch("X"),f.pitch("Y"),measured));
        }
        spans.sort(Comparator.comparingLong(Span::start));
        for (int i=1;i<spans.size();i++)
            if (spans.get(i).start<spans.get(i-1).end)
                throw new IOException("Overlapping MCD image or acquisition byte ranges");
        return List.copyOf(result);
    }
}
