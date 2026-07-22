# skin-reaction-rdf

Defensive RDF transformation of the 404-row TDC Skin Reaction benchmark. Each row
is represented as a source-derived binary classification attached to a standard
InChIKey compound—not as a newly asserted primary assay result. The graph records
the rLLNA/ICCVAM method family and Alves publication provenance while explicitly
stating that per-row dose, protocol, study citation, and potency were lost in the
two-column benchmark packaging.

The source overlaps SkinSensDB for 321 structures and adds 83 structures, so it is
not a strict duplicate. However, TDC says its individual dataset license is not
specified and Hugging Face reports it as unknown. Generated artifact publication
is blocked until the original data rights are confirmed. Code and validation
reports are independently distributable.
