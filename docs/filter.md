---
icon: amdockvs/filter
---

# <span class="tool-heading-icon tool-heading-icon--filter" aria-hidden="true"></span> Filter

**Filter** applies property rules to small-molecule records in the project.
Use it to exclude molecules that fail your criteria, recover molecules
previously excluded by this filter, or save matching molecules as a set.
Open the tool from the left rail. The **Source** panel defines which molecules
the filter evaluates.

![](images/AMDockVS_filter.png)

## 1. Choose the source

Under **Source**, select **Small Molecules** as the **Molecule Type**.
The other listed types—proteins, peptides, nucleotides, and polymers—do not
yet have filter criteria in this panel.

Choose a **Target**:

- **Outside Sets** — Molecules that do not belong to a set.
- **Inside Sets** — Molecules belonging to sets.
- **All Molecules** — Include molecules regardless of set membership.
- **Specific Set** — Choose one saved set from the **Set** list.

**Usage** further restricts the source to **General**, **Reference**,
**Derived**, **General + Reference**, or **All**. The panel's Target and Usage
controls define the filter source; review them before applying an action.

## 2. Choose an action

- **Enrich - exclude failing molecules** evaluates active molecules and marks
  those that fail as excluded. The records remain in the project.
- **Recover - re-include filter-excluded that now pass** evaluates excluded
  molecules and restores those that pass the new criteria. It only recovers
  exclusions made by this Filter tool; exclusions made manually or by other
  tools remain in place.
- **Tag matches to a set (no state change)** saves matching active molecules
  into the named set without changing their exclusion state. Enter the name
  under **Tag into set**.

## 3. Add criteria

Select **Add Rule**, choose a property and comparison operator, and enter its
value when required. Add more rows to combine criteria; a molecule must pass
every rule. Use **Remove** beside a row to discard it.

Available numeric properties include molecular weight, logP, hydrogen-bond
donors and acceptors, TPSA, rotatable bonds, fragment count, total and aromatic
ring counts, heteroatom and heavy-atom counts, formal charge, fraction Csp3,
and total atom count. Numeric rules support `<`, `<=`, `>`, `>=`, and `=`.

**PAINS Matches** and **Ro5 Violations** use **is empty** or **has any**.
For example, **PAINS Matches → is empty** keeps molecules with no detected
PAINS matches. **Ro5 Violations → is empty** requires no recorded Rule of 5
violations.

For a molecular-weight interval, add two rules, such as **MW (Da) >= 200**
and **MW (Da) <= 500**. These are example bounds; choose limits appropriate
to your compound collection.

![](images/AMDockVS_filter_newrule.png)

## 4. Review counts and apply

Select **Preview Filter**, or **Preview Tag to Set** for the tagging action.
The progress bar and **Jobs** show how many molecules have been checked.
The same job calculates the properties required by the rules and appends
each batch of results as a Strata IPC shard in the project's cache. The preview
checks cheaper rules first and skips the remaining calculations once a molecule fails.
The counts appear in the Filter panel. Requesting the same preview again
opens the saved result.

For PAINS acceleration, install **nvMolKit** in **Settings → External tools**.
For a Ray cluster, select the tool under **Settings → Hosts** for each GPU host,
then use that Ray executor for previews. AMDockVS sends PAINS work to hosts that
pass its CUDA and nvMolKit probe. RDKit evaluates batches on CPU when no eligible
GPU is available or an nvMolKit calculation fails.

**Persist descriptors** is checked by default. It saves calculated values
such as atom counts and PAINS matches to the molecule records. Clear it to
keep the calculated values in the preview. The summary reports any
molecules the job could not evaluate.

Select **Apply Preview** to confirm the changes. Canceling the confirmation
keeps the preview available for later.

After applying, review the summary and open the Ligands catalog to inspect
the resulting scope or saved set. You can use a saved set as input to
[Diversity](diversity.md) or select its members for
[Docking Studio](docking_studio.md).

## 5. Review and undo cuts

The **Cuts** list groups every excluded molecule by the reason it was
excluded. Each filter **Apply** writes its own reason, with the date and the
rules it used, so two filter runs appear as two cuts. Exclusions written by
other tools appear too: [Diversity](diversity.md) picks, failed preparations,
and manual exclusions.

Select a cut and choose **Re-include** to bring all of its molecules back,
whether or not they pass the current rules. **Recover** differs: it
re-includes only the filter-excluded molecules that pass the rules you set.
