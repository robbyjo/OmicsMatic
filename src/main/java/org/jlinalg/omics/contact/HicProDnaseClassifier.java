/* Copyright (C) 2026 JLinAlg contributors.
 * Source behavior: HiC-Pro v3.1.0 mapped_2hic_dnase.py,
 * Copyright 2015 Institut Curie; Nicolas Servant and Eric Viara.
 * The original file permits GPL version 2 or 3; this implementation uses GPL version 3.
 * SPDX-License-Identifier: GPL-3.0-only
 */
package org.jlinalg.omics.contact;

import java.util.Objects;
import org.jlinalg.omics.contact.HicProRestrictionClassifier.Kind;
import org.jlinalg.omics.contact.HicProRestrictionClassifier.Read;

/** Original no-restriction-fragment interaction classification, including strict positional ties. */
public final class HicProDnaseClassifier {
    private HicProDnaseClassifier(){ }
    public record Outcome(Kind kind,Long cisDistance,String orientation) { }
    public static Outcome classify(Read first,Read second,Long minimumCisDistance) {
        Objects.requireNonNull(first);Objects.requireNonNull(second);
        if(!first.name().equals(second.name()))throw new IllegalArgumentException("Original mate identities differ; no identifier repair");
        if(first.unmapped()||second.unmapped())return new Outcome(Kind.SI,null,null);
        Long distance=first.referenceId()==second.referenceId()?Math.abs(first.fivePrime()-second.fivePrime()):null;
        if(minimumCisDistance!=null&&distance!=null&&distance<minimumCisDistance)return new Outcome(Kind.FILT,distance,null);
        boolean ordered=first.referenceId()==second.referenceId()?first.fivePrime()<second.fivePrime():first.referenceId()<second.referenceId();
        Read left=ordered?first:second,right=ordered?second:first;
        return new Outcome(Kind.VI,distance,(left.reverse()?"R":"F")+(right.reverse()?"R":"F"));
    }
}
