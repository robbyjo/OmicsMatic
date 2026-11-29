/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-only */
package org.jlinalg.omics.contact;
import org.junit.jupiter.api.Test;
import org.jlinalg.omics.contact.HicProRestrictionClassifier.*;
import static org.junit.jupiter.api.Assertions.*;
class HicProDnaseClassifierTest {
    private static Read r(int chr,int start,boolean reverse){return new Read("read",chr==0?"chr1":"chr2",chr,start,10,reverse,false);}
    private static Read unmapped(){return new Read("read",null,-1,-1,0,false,true);}
    @Test void unsetMinimumKeepsShortCisContacts(){var o=HicProDnaseClassifier.classify(r(0,10,false),r(0,70,true),null);assertEquals(Kind.VI,o.kind());assertEquals(69L,o.cisDistance());assertEquals("FR",o.orientation());}
    @Test void minimumDistanceUsesInclusiveBoundary(){assertEquals(Kind.VI,HicProDnaseClassifier.classify(r(0,10,false),r(0,70,true),69L).kind());assertEquals(Kind.FILT,HicProDnaseClassifier.classify(r(0,10,false),r(0,70,true),70L).kind());}
    @Test void transContactsRetainNullDistanceAndReferenceIdOrder(){var o=HicProDnaseClassifier.classify(r(1,10,true),r(0,70,false),100000L);assertEquals(Kind.VI,o.kind());assertNull(o.cisDistance());assertEquals("FR",o.orientation());}
    @Test void exactFivePrimeTieOrdersSecondMateFirst(){assertEquals("RF",HicProDnaseClassifier.classify(r(0,20,false),r(0,11,true),null).orientation());assertEquals("FR",HicProDnaseClassifier.classify(r(0,11,true),r(0,20,false),null).orientation());}
    @Test void eitherOrBothUnmappedAreSingleEndBeforeAnyDistanceFiltering(){for(Read[] pair:new Read[][]{{unmapped(),r(0,10,false)},{r(0,10,false),unmapped()},{unmapped(),unmapped()}}){var o=HicProDnaseClassifier.classify(pair[0],pair[1],100000L);assertEquals(Kind.SI,o.kind());assertNull(o.cisDistance());assertNull(o.orientation());}}
    @Test void filteredContactRetainsSourceDistanceWithoutValidOrientation(){var o=HicProDnaseClassifier.classify(r(0,10,false),r(0,70,true),100L);assertEquals(69L,o.cisDistance());assertNull(o.orientation());}
    @Test void noFragmentEqualityRuleAppliesToDnaseContacts(){var o=HicProDnaseClassifier.classify(r(0,10,false),r(1,70,true),null);assertEquals(Kind.VI,o.kind());assertEquals(Kind.DE,HicProRestrictionClassifier.classify(r(0,10,false),r(1,70,true),new Index(java.util.List.of(new Fragment("chr1",0,100,"a"),new Fragment("chr2",0,100,"b"))),new Settings(null,null,null,null,null)).kind());}
    @Test void negativeSourceMinimumIsNotSilentlyClamped(){assertEquals(Kind.VI,HicProDnaseClassifier.classify(r(0,10,false),r(0,10,false),-1L).kind());}
    @Test void differentMateIdentitiesAreRefused(){assertThrows(IllegalArgumentException.class,()->HicProDnaseClassifier.classify(r(0,10,false),new Read("other","chr1",0,70,10,true,false),null));}
}
