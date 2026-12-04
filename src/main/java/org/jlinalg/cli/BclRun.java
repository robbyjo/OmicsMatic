/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.*;
import javax.xml.XMLConstants;
import javax.xml.parsers.*;
import org.w3c.dom.*;

/** RunInfo and the selected classic, per-tile BCL layout. */
record BclRun(Path root, String prefix, List<Read> reads, int lanes, int tilesPerLane, Set<String> declaredTiles) {
    record Read(int start,int length,boolean index) {}
    record Tile(int lane,int number) {}
    static BclRun open(Path root) throws Exception {
        var factory=DocumentBuilderFactory.newInstance();
        factory.setFeature("http://apache.org/xml/features/disallow-doctype-decl",true);
        factory.setAttribute(XMLConstants.ACCESS_EXTERNAL_DTD,"");
        factory.setAttribute(XMLConstants.ACCESS_EXTERNAL_SCHEMA,"");
        Document doc=factory.newDocumentBuilder().parse(root.resolve("RunInfo.xml").toFile());
        Element run=(Element)doc.getElementsByTagName("Run").item(0);
        if (run==null) throw new IOException("Missing Run element in RunInfo.xml");
        String prefix=text(run,"Instrument")+":"+identifier(run.getAttribute("Number"))+":"+text(run,"Flowcell");
        List<Read> reads=new ArrayList<>();
        int start=0,indexCount=0;
        NodeList rs=run.getElementsByTagName("Read");
        for(int i=0;i<rs.getLength();i++) {
            Element r=(Element)rs.item(i);
            if(positive(r,"Number")!=i+1) throw new IOException("Read numbers must be consecutive");
            int cycles=positive(r,"NumCycles");
            boolean index=switch(r.getAttribute("IsIndexedRead")) {
                case "Y" -> true; case "N" -> false; default -> throw new IOException("Invalid IsIndexedRead");
            };
            if(index) indexCount++;
            reads.add(new Read(start,cycles,index));
            start=Math.addExact(start,cycles);
        }
        if(reads.size()-indexCount<1 || reads.size()-indexCount>2 || indexCount>2)
            throw new IOException("Expected one or two template reads and up to two index reads");
        Element layout=(Element)run.getElementsByTagName("FlowcellLayout").item(0);
        if(layout==null) throw new IOException("Missing FlowcellLayout");
        int tiles=Math.multiplyExact(Math.multiplyExact(positive(layout,"SurfaceCount"),positive(layout,"SwathCount")),positive(layout,"TileCount"));
        if(layout.hasAttribute("SectionPerLane")) tiles=Math.multiplyExact(tiles,positive(layout,"SectionPerLane"));
        Set<String> declared=new HashSet<>();
        NodeList list=layout.getElementsByTagName("Tile");
        for(int i=0;i<list.getLength();i++) declared.add(list.item(i).getTextContent().strip());
        return new BclRun(root,prefix,List.copyOf(reads),positive(layout,"LaneCount"),tiles,Set.copyOf(declared));
    }
    static String identifier(String value) throws IOException {
        if(!value.matches("[A-Za-z0-9][A-Za-z0-9._-]*")) throw new IOException("Invalid instrument, sample or run identifier: "+value);
        return value;
    }
    private static String text(Element e,String tag) throws IOException {
        NodeList n=e.getElementsByTagName(tag);
        if(n.getLength()!=1) throw new IOException("Expected one "+tag);
        return identifier(n.item(0).getTextContent().strip());
    }
    private static int positive(Element e,String key) throws IOException {
        int n=Integer.parseInt(e.getAttribute(key));
        if(n<=0) throw new IOException("Invalid "+key);
        return n;
    }
    static String laneName(int lane) { return String.format(Locale.ROOT,"L%03d",lane); }
    Path lane(Tile tile) { return root.resolve("Data/Intensities/BaseCalls").resolve(laneName(tile.lane)); }
    static List<Integer> numbers(String value) throws IOException {
        SortedSet<Integer> result=new TreeSet<>();
        for(String field:value.split(",",-1)) {
            int n=Integer.parseInt(field);
            if(n<=0 || !result.add(n)) throw new IOException("Expected distinct positive numbers: "+value);
        }
        return List.copyOf(result);
    }
    List<Tile> select(String selectedLanes,String selectedTiles,BclCbcl cbcl,Map<Path,String> hashes,Map<Integer,BclLaneInput> aggregated) throws IOException {
        List<Integer> requested=selectedLanes==null ? java.util.stream.IntStream.rangeClosed(1,lanes).boxed().toList() : numbers(selectedLanes);
        List<Tile> result=new ArrayList<>();
        for(int l:requested) {
            if(l>lanes) throw new IOException("Lane outside RunInfo: "+l);
            Path first=lane(new Tile(l,0)).resolve("C1.1");
            SortedSet<Integer> present=new TreeSet<>();
            BclLaneInput layout = BclLaneInput.discover(l, first.getParent(), hashes);
            if (layout != null) {
                aggregated.put(l, layout);
                present.addAll(layout.tiles());
            } else {
                if (!Files.isDirectory(first)) throw new IOException("Missing cycle directory or aggregated lane BCI: " + first);
                var pattern=Pattern.compile("s_"+l+"_(\\d+)\\.bcl(?:\\.gz)?");
                try(var files=Files.list(first)) {
                    for(Path f:files.toList()) {
                        Matcher m=pattern.matcher(f.getFileName().toString());
                        if(m.matches() && !present.add(Integer.parseInt(m.group(1)))) throw new IOException("Duplicate tile in "+first);
                    }
                }
                var blocks=cbcl.blocks(first,hashes);
                if(!blocks.isEmpty() && !present.isEmpty()) throw new IOException("Mixed classic BCL and CBCL in "+first);
                present.addAll(blocks.keySet());
            }
            List<Integer> chosen=selectedTiles==null ? List.copyOf(present) : numbers(selectedTiles);
            if(chosen.isEmpty() || !present.containsAll(chosen)) throw new IOException("Requested tile absent in lane "+l);
            if(selectedTiles==null) {
                Set<Integer> declared=new TreeSet<>();
                for(String id:declaredTiles) if(id.startsWith(l+"_")) declared.add(Integer.parseInt(id.substring(id.indexOf('_')+1)));
                if(declared.isEmpty() ? present.size()!=tilesPerLane : !present.equals(declared))
                    throw new IOException("Incomplete tile population in lane "+l+". Use --tiles only for an intentional subset.");
            }
            for(int n:chosen) result.add(new Tile(l,n));
        }
        return result;
    }
    int cycles(){Read last=reads.get(reads.size()-1);return last.start+last.length;}
}
