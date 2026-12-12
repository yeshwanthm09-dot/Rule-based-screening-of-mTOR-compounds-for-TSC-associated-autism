import collections
import statistics

Fact = collections.namedtuple("Fact", ["name", "compound", "value", "detail", "document"],
defaults=[None, None, None])

def payload(fact):
 parts = [fact.value, fact.detail, fact.document]
 while len(parts) > 0 and parts[-1] is None:
 parts.pop()
 return tuple(parts)
def fact_values(facts, name, field):
found = []
 for fact in facts:
 if fact.name == name:
found.append(getattr(fact, field))
return found

def fact_names(facts):
names = []
 for fact in facts:
 names.append(fact.name)
return names

def make_settings(ic50_cutoff_nm=1000.0, max_lipinski_violations=1, min_confidence=8,
 require_exact_relation=True, apply_cns_rule=True,
 cns_max_mw=450.0, cns_max_logp=4.0, cns_max_tpsa=90.0, cns_max_hbd=3,
 lead_ic50_cutoff_nm=100.0, min_documents=2):
    return {
        "ic50_cutoff_nm": ic50_cutoff_nm,
        "max_lipinski_violations": max_lipinski_violations,
        "min_confidence": min_confidence,
        "require_exact_relation": require_exact_relation,
        "apply_cns_rule": apply_cns_rule,
        "cns_max_mw": cns_max_mw,
        "cns_max_logp": cns_max_logp,
        "cns_max_tpsa": cns_max_tpsa,
        "cns_max_hbd": cns_max_hbd,
        "lead_ic50_cutoff_nm": lead_ic50_cutoff_nm,
        "min_documents": min_documents,
    }


def rule_1_evidence_admissible(facts, settings):
    new = []
    for fact in list(facts):
        if fact.name != "activity_record":
            continue
        record = fact.value
        if record["target_organism"] != "Homo sapiens":
            continue
        if record["bao_label"] != "single protein format":
            continue
        if (record["confidence_score"] is None
                or record["confidence_score"] < settings["min_confidence"]):
            continue
        if record["standard_units"] != "nM" or record["standard_value"] is None:
            continue
        if record["data_validity_comment"] is not None:
            continue
        if settings["require_exact_relation"] and record["standard_relation"] != "=":
            continue
        new.append(Fact("admissible_ic50", fact.compound, record["standard_value"],
                        record["assay_chembl_id"], record["document_chembl_id"]))
    return new


def rule_2_summarise_potency(facts, settings):
    values = fact_values(facts, "admissible_ic50", "value")
    if len(values) == 0:
        return []
    compound = fact_values(facts, "admissible_ic50", "compound")[0]
    return [Fact("representative_ic50_nm", compound, statistics.median(values), len(values))]


def rule_3_potency_decision(facts, settings):
new = []
    for fact in facts:
 if fact.name != "representative_ic50_nm":
 continue
 if fact.value <= settings["ic50_cutoff_nm"]:
  new.append(Fact("meets_potency", fact.compound, fact.value))
   else:
  new.append(Fact("fails_potency", fact.compound, fact.value))
 return new

def rule_4_lipinski(facts, settings):
 new = []
 for fact in facts:
 if fact.name != "physchem":
 continue
 properties = fact.value
broken = []
if properties["mw"] > 500.0:
broken.append("MW>500")
if properties["logp"] > 5.0:
 broken.append("logP>5")
 if properties["hbd"] > 5:
 broken.append("HBD>5")
 if properties["hba"] > 10:
 broken.append("HBA>10")
 new.append(Fact("lipinski_violations", fact.compound, len(broken), broken))
 if len(broken) <= settings["max_lipinski_violations"]:
 new.append(Fact("meets_lipinski", fact.compound, len(broken)))
  else:
 new.append(Fact("fails_lipinski", fact.compound, len(broken)))
 return new

def rule_5_cns_exposure(facts, settings):
new = []
for fact in facts:
if fact.name != "physchem":
continue
properties = fact.value
if properties["tpsa"] is None:
 new.append(Fact("cns_unknown", fact.compound))
 continue
 broken = []
 if properties["mw"] > settings["cns_max_mw"]:
 broken.append("MW>" + str(settings["cns_max_mw"]))
 if properties["logp"] > settings["cns_max_logp"]:
 broken.append("logP>" + str(settings["cns_max_logp"]))
 if properties["tpsa"] > settings["cns_max_tpsa"]:
 broken.append("TPSA>" + str(settings["cns_max_tpsa"]))
 if properties["hbd"] > settings["cns_max_hbd"]:
 broken.append("HBD>" + str(settings["cns_max_hbd"]))
 if len(broken) == 0:
 new.append(Fact("meets_cns_profile", fact.compound))
 else:
new.append(Fact("fails_cns_profile", fact.compound, broken))
return new

def rule_6_pathway_relevance(facts, settings):
for fact in facts:
if fact.name == "target_on_tsc_pathway":
return [Fact("pathway_relevant", fact.compound)]
return []


def rule_7_tier_a(facts, settings):
names = fact_names(facts)
if "meets_potency" in names and "meets_lipinski" in names and "pathway_relevant" in names:
compound = fact_values(facts, "meets_potency", "compound")[0]
return [Fact("tier_a_prioritised", compound)]
return []


def rule_8_tier_b(facts, settings):
names = fact_names(facts)
if "tier_a_prioritised" in names and "meets_cns_profile" in names:
 compound = fact_values(facts, "tier_a_prioritised", "compound")[0]
 return [Fact("tier_b_prioritised", compound)]
return []

def rule_9_corroborated_evidence(facts, settings):
documents = set()
compound = None
for fact in facts:
if fact.name == "admissible_ic50":
documents.add(fact.document)
compound = fact.compound
if compound is None:
return []
if len(documents) >= settings["min_documents"]:
return [Fact("corroborated_by_documents", compound, len(documents))]
return [Fact("single_report_only", compound, len(documents))]


def rule_10_tier_c(facts, settings):
names = fact_names(facts)
if "tier_b_prioritised" not in names:
 return []
for fact in facts:
 if fact.name == "representative_ic50_nm" and fact.value <= settings["lead_ic50_cutoff_nm"]:
 return [Fact("tier_c_lead_candidate", fact.compound)]
 return []


ALL_RULES = [
    ("R1_evidence_admissible", rule_1_evidence_admissible),
    ("R2_summarise_potency", rule_2_summarise_potency),
    ("R3_potency_decision", rule_3_potency_decision),
    ("R4_lipinski_rule_of_five", rule_4_lipinski),
    ("R5_cns_exposure", rule_5_cns_exposure),
    ("R6_pathway_relevance", rule_6_pathway_relevance),
    ("R7_tier_a_shortlist", rule_7_tier_a),
    ("R8_tier_b_shortlist", rule_8_tier_b),
    ("R9_corroborated_evidence", rule_9_corroborated_evidence),
    ("R10_tier_c_lead_candidates", rule_10_tier_c),
]


def forward_chain(starting_facts, settings):
 facts = list(starting_facts)
 seen = set()
 for fact in facts:
 seen.add(repr(fact))
 trace = []
 keep_going = True
  passes = 0
 while keep_going and passes < 10:
 keep_going = False
 passes = passes + 1
 for rule_name, rule_function in ALL_RULES:
 if rule_name == "R5_cns_exposure" and not settings["apply_cns_rule"]:
  continue
  produced = rule_function(facts, settings)
  for fact in produced:
  key = repr(fact)
  if key not in seen:
  seen.add(key)
   facts.append(fact)
   trace.append((rule_name, fact))
   keep_going = True
   return facts, trace


def classify(facts, settings):
names = fact_names(facts)
 if "physchem" not in names:
 return "INSUFFICIENT_EVIDENCE", "no calculated physicochemical properties in ChEMBL"
 if "admissible_ic50" not in names:
  return ("INSUFFICIENT_EVIDENCE",
 "no human single-protein mTOR IC50 that meets the evidence rule")
  if "fails_potency" in names:
  value = fact_values(facts, "fails_potency", "value")[0]
  return "EXCLUDED", "median IC50 " + str(round(value, 1)) + " nM is above the cutoff"
  if "fails_lipinski" in names:
  broken = fact_values(facts, "lipinski_violations", "detail")[0]
  return "EXCLUDED", "Lipinski violations: " + ", ".join(broken)
  if "tier_c_lead_candidate" in names:
  return "PRIORITISED_TIER_C", "potent at the lead cutoff, Lipinski-compliant and CNS-like"
  if settings["apply_cns_rule"] and "tier_b_prioritised" in names:
  return ("PRIORITISED_TIER_B",
  "passes potency, Lipinski and the CNS exposure rule but sits above"
  " the lead potency cutoff")
  if "tier_a_prioritised" in names:
  if settings["apply_cns_rule"]:
  broken = fact_values(facts, "fails_cns_profile", "value")
  if len(broken) > 0:
  detail = ", ".join(broken[0])
  else:
  detail = "CNS descriptors missing"
  return ("PRIORITISED_TIER_A",
  "passes potency and Lipinski but not the CNS rule ("
  + detail + ")")
  return "PRIORITISED_TIER_A", "passes potency and Lipinski"
  return "INSUFFICIENT_EVIDENCE", "rules did not reach a decision"
