/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import java.io.IOException;
import java.nio.file.Path;
import java.util.List;
import javax.xml.XMLConstants;
import javax.xml.parsers.DocumentBuilderFactory;
import org.w3c.dom.Element;
import org.w3c.dom.Node;

final class DropEstInput {
    private DropEstInput() {}
    record Tags(String cell,String umi,String gene,boolean hasReadType) {}

    private static Element child(Element parent,String name) {
        if (parent==null) return null;
        for (Node node=parent.getFirstChild();node!=null;node=node.getNextSibling())
            if (node instanceof Element e && name.equals(e.getTagName())) return e;
        return null;
    }

    private static String tag(Element parent,String key,String fallback) throws IOException {
        Element value=child(parent,key);
        String name=value==null?fallback:value.getTextContent().strip();
        if (!name.matches("[A-Za-z][A-Za-z0-9]")) throw new IOException("Invalid two-character BAM tag for "+key);
        return name;
    }

    static Tags tags(Path config) throws Exception {
        var factory=DocumentBuilderFactory.newInstance();
        factory.setFeature("http://apache.org/xml/features/disallow-doctype-decl",true);
        factory.setAttribute(XMLConstants.ACCESS_EXTERNAL_DTD,"");
        factory.setAttribute(XMLConstants.ACCESS_EXTERNAL_SCHEMA,"");
        var root=factory.newDocumentBuilder().parse(config.toFile()).getDocumentElement();
        if (!root.getTagName().equals("config")) throw new IOException("Expected dropEst XML root config");
        var tags=child(child(root,"Estimation"),"BamTags");
        var type=child(child(tags,"Type"),"tag");
        return new Tags(tag(tags,"cb","CB"),tag(tags,"umi","UB"),tag(tags,"gene","GX"),
                type!=null && !type.getTextContent().isBlank());
    }

    static void check(List<Path> bams,Tags tags,boolean geneFromTag) throws IOException {
        boolean found=false;
        var factory=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT);
        for (Path bam:bams) {
            try (SamReader records=factory.open(bam)) {
                if (!records.type().name().equals("BAM")) throw new IOException("Supply a binary aligned BAM: "+bam);
                if (!found) for (var record:records) {
                    if (!record.getReadUnmappedFlag() && record.getAttribute(tags.cell()) instanceof String
                            && record.getAttribute(tags.umi()) instanceof String
                            && (!geneFromTag || record.getAttribute(tags.gene()) instanceof String)) { found=true;break; }
                }
            }
        }
        if (!found) throw new VariantScoreAnalysis.Unavailable("No mapped read carries the configured cell and UMI tags "+tags.cell()+","+tags.umi()+
                (geneFromTag?" and gene tag "+tags.gene():"")+". Supply the aligned tagged BAM, matching XML and an optional GTF for assignment by coordinates");
    }
}