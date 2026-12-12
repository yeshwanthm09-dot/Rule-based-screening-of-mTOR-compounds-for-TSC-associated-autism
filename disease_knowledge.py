PATHWAY_FACTS = [
   ("gene_causes_disease", "TSC1", "tuberous_sclerosis_complex"),
  ("gene_causes_disease", "TSC2", "tuberous_sclerosis_complex"),
  ("protein_forms_complex", "TSC1", "TSC_complex"),
  ("protein_forms_complex", "TSC2", "TSC_complex"),
  ("complex_inhibits", "TSC_complex", "RHEB"),
  ("protein_activates", "RHEB", "MTOR"),
  ("protein_is_part_of", "MTOR", "mTORC1"),
  ("protein_is_part_of", "MTOR", "mTORC2"),
  ("loss_of_function_causes", "TSC_complex", "constitutive_mTORC1_signalling"),
  ("disease_has_feature", "tuberous_sclerosis_complex", "autism_spectrum_disorder"),
  ("feature_prevalence", "tuberous_sclerosis_complex", "autism_spectrum_disorder", 0.40),
  ("mechanism_supported_by", "constitutive_mTORC1_signalling",
   "Samanta_2020_PediatrNeurol_review"),
  ("clinical_trial_outcome", "everolimus", "autism_outcomes_in_TSC", "no_significant_benefit"),
  ("trial_reference", "everolimus", "Overwater_2019_Neurology_RCT"),
   ("drug_class_is", "everolimus", "rapalog"),
   ("drug_class_is", "sirolimus", "rapalog"),
   ("drug_class_is", "temsirolimus", "rapalog"),
   ("rapalogs_are", "rapalog", "allosteric_FKBP12_dependent_mTORC1_inhibitor"),
  ("brain_requirement", "autism_spectrum_disorder", "central_nervous_system_exposure_required"),
]

KNOWN_MTOR_INHIBITORS = [
 "SIROLIMUS", "EVEROLIMUS", "TEMSIROLIMUS", "ZOTAROLIMUS",
 "HOMOTEMSIROLIMUS A", "HOMOTEMSIROLIMUS B", "HOMOTEMSIROLIMUS C",
  "AZD-8055", "SAPANISERTIB", "VISTUSERTIB", "TORIN1", "OSI-027",
  "Ku-0063794", "ONATASERTIB", "CC-115", "SAMOTOLISIB", "MTI-31",
  "VS-5584", "PKI-179", "PF-04691502", "DACTOLISIB", "OMIPALISIB",
  "GEDATOLISIB", "APITOLISIB", "VOXTALISIB", "BIMIRALISIB", "PAXALISIB",
  "BGT-226 FREE BASE", "PI-103", "RG-7603", "GSK-1059615", "LY-294002",
]

NOT_MTOR_DIRECTED = [
 "CAFFEINE", "CHLOROQUINE", "BUDESONIDE", "DASATINIB", "DASATINIB ANHYDROUS",
  "GEFITINIB", "SORAFENIB", "SUNITINIB", "STAUROSPORINE", "INFIGRATINIB",
  "INFIGRATINIB PHOSPHATE", "BEMCENTINIB", "REBASTINIB", "PLX-5622", "LGH-447",
  "KU-55933", "BERZOSERTIB", "CERALASERTIB", "CAMONSERTIB", "NEDISERTIB",
  "AZD-7648", "AZD-1390", "LARTESERTIB", "TACROLIMUS ANHYDROUS", "GPI-1046",
  "IDELALISIB", "ALPELISIB", "LENIOLISIB", "FIMEPINOSTAT", "AZD-6482",
]


def pathway_links_target_to_disease(target_gene, disease):
 facts = set(PATHWAY_FACTS)
 reached = set()
 for fact in facts:
 if fact[0] == "gene_causes_disease" and fact[2] == disease:
 reached.add(fact[1])
 changed = True
 while changed:
 changed = False
 for fact in facts:
  if (fact[0] == "protein_forms_complex" and fact[1] in reached
  and fact[2] not in reached):
   reached.add(fact[2])
   changed = True
   if fact[0] == "complex_inhibits" and fact[1] in reached and fact[2] not in reached:
   reached.add(fact[2])
   changed = True
    if fact[0] == "protein_activates" and fact[1] in reached and fact[2] not in reached:
    reached.add(fact[2])
    changed = True
    return target_gene in reached, sorted(reached)
