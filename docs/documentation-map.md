# Documentation Map

Status: active

Start with [installation and a first image](../README.md#installation).
For simulations, the user guide covers the Julia API and YAML graph definitions.
Use the model cookbook for complete workflows and the validity matrix to
check the assumptions behind a result.

## User Docs

- [`user-guide.md`](./user-guide.md)
- [`model-cookbook.md`](./model-cookbook.md)
- [`proper-integration-guide.md`](./proper-integration-guide.md)
- [`api-reference.md`](./api-reference.md)
- [`julia-tutorial-mappings.md`](./julia-tutorial-mappings.md)

## Maintainer Docs

- [`maintainer-architecture.md`](./maintainer-architecture.md)
- [`runtime-dataflow.md`](./runtime-dataflow.md)
- [`extension-guide.md`](./extension-guide.md)
- [`roadmap.md`](./roadmap.md)

## Validation Docs

- [`supported-production-surfaces.md`](./supported-production-surfaces.md)
- [`release-validation-runbook.md`](./release-validation-runbook.md)
- [`backend-validation-guide.md`](./backend-validation-guide.md)
- [`model-validity-matrix.md`](./model-validity-matrix.md)

## Policy Docs

- [`glossary.md`](./glossary.md), canonical scientific and API terminology
- [`deterministic-simulation.md`](./deterministic-simulation.md)
- [`units-policy.md`](./units-policy.md)

## Adding New Docs

- Prefer updating an existing document.
- Add a new top-level document only when it is a durable guide or runbook.
- Do not add one-off plans, audit notes, or temporary triage documents under
  `docs/`; use issues, PR descriptions, or git history for those records.
- Every top-level Markdown document must include `Status: active` near the top.
