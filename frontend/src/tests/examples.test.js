import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { describe, it, expect } from 'vitest';
import examples from '../data/examples.json';

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const searchBarPath = path.resolve(__dirname, '../components/SearchBar.jsx');

describe('examples.json and quick chips', () => {
  it('records UniProt attribution metadata', () => {
    expect(examples).toHaveProperty('metadata');
    expect(examples.metadata.target_names_source).toBe('UniProt (CC BY 4.0)');
    expect(examples.metadata.target_names_retrieved_at).toMatch(/^\d{4}-\d{2}-\d{2}$/);
    expect(Array.isArray(examples.metadata.fallback_target_ids)).toBe(true);
  });

  it('has well-formed drug examples, sorted groups, and verified quick chips', () => {
    expect(examples).toHaveProperty('drug');
    expect(Array.isArray(examples.drug.categories)).toBe(true);
    expect(examples.drug.categories.length).toBeGreaterThan(0);

    const seenCategories = new Set();
    const seenQueries = new Set();
    const seenChemblIds = new Set();
    const seenNames = new Set();
    let total = 0;

    for (const category of examples.drug.categories) {
      expect(typeof category.name).toBe('string');
      expect(category.name.trim().length).toBeGreaterThan(0);
      expect(seenCategories.has(category.name)).toBe(false);
      seenCategories.add(category.name);

      expect(Array.isArray(category.items)).toBe(true);
      expect(category.items.length).toBeGreaterThan(0);

      const namesInCat = category.items.map((item) => item.name.toLowerCase());
      const sortedNamesInCat = [...namesInCat].sort((a, b) => a.localeCompare(b));
      expect(namesInCat).toEqual(sortedNamesInCat);

      for (const item of category.items) {
        expect(typeof item.name).toBe('string');
        expect(item.name.trim().length).toBeGreaterThan(0);
        expect(typeof item.chembl_id).toBe('string');
        expect(item.chembl_id).toMatch(/^CHEMBL\d+$/);
        expect(typeof item.query).toBe('string');
        expect(item.query.trim().length).toBeGreaterThan(0);

        const qKey = item.query.trim().toUpperCase();
        const nameKey = item.name.trim().toUpperCase();
        expect(seenQueries.has(qKey)).toBe(false);
        expect(seenChemblIds.has(item.chembl_id)).toBe(false);
        expect(seenNames.has(nameKey)).toBe(false);

        seenQueries.add(qKey);
        seenChemblIds.add(item.chembl_id);
        seenNames.add(nameKey);
        total += 1;
      }
    }

    expect(total).toBeGreaterThanOrEqual(40);

    // Quick chips come from examples.json and match verified entries
    expect(Array.isArray(examples.drug.quick)).toBe(true);
    expect(examples.drug.quick.length).toBeGreaterThanOrEqual(4);
    const seenQuickDrugs = new Set();
    for (const chip of examples.drug.quick) {
      expect(typeof chip.label).toBe('string');
      expect(chip.label.trim().length).toBeGreaterThan(0);
      expect(typeof chip.query).toBe('string');
      const qKey = chip.query.trim().toUpperCase();
      expect(seenQuickDrugs.has(qKey)).toBe(false);
      expect(seenQueries.has(qKey)).toBe(true);
      seenQuickDrugs.add(qKey);
    }
  });

  it('has well-formed target examples with unique UniProt display labels and verified quick chips', () => {
    expect(examples).toHaveProperty('target');
    expect(Array.isArray(examples.target.categories)).toBe(true);
    expect(examples.target.categories.length).toBeGreaterThan(0);

    const seenCategories = new Set();
    const seenIds = new Set();
    const seenQueries = new Set();
    const seenLabels = new Set();
    let total = 0;

    for (const category of examples.target.categories) {
      expect(typeof category.name).toBe('string');
      expect(category.name.trim().length).toBeGreaterThan(0);
      expect(seenCategories.has(category.name)).toBe(false);
      seenCategories.add(category.name);

      expect(Array.isArray(category.items)).toBe(true);
      expect(category.items.length).toBeGreaterThan(0);

      const sortKeys = category.items.map((item) =>
        `${(item.gene || item.id).toLowerCase()}\u0000${item.name.toLowerCase()}\u0000${item.id}`
      );
      const sortedKeys = [...sortKeys].sort((a, b) => (a < b ? -1 : a > b ? 1 : 0));
      expect(sortKeys).toEqual(sortedKeys);

      for (const item of category.items) {
        expect(typeof item.id).toBe('string');
        expect(item.id.trim().length).toBeGreaterThan(0);
        expect(typeof item.gene).toBe('string');
        expect(typeof item.name).toBe('string');
        expect(item.name.trim().length).toBeGreaterThan(0);
        expect(typeof item.label).toBe('string');
        expect(item.label.trim().length).toBeGreaterThan(0);
        expect(typeof item.query).toBe('string');
        expect(item.query.trim()).toBe(item.id.trim());

        const idKey = item.id.trim().toUpperCase();
        const qKey = item.query.trim().toUpperCase();
        expect(seenIds.has(idKey)).toBe(false);
        expect(seenQueries.has(qKey)).toBe(false);
        expect(seenLabels.has(item.label)).toBe(false);

        seenIds.add(idKey);
        seenQueries.add(qKey);
        seenLabels.add(item.label);
        total += 1;
      }
    }

    expect(total).toBeGreaterThanOrEqual(40);

    // Quick chips come from examples.json and match verified entries
    expect(Array.isArray(examples.target.quick)).toBe(true);
    expect(examples.target.quick.length).toBeGreaterThanOrEqual(4);
    const seenQuickTargets = new Set();
    for (const chip of examples.target.quick) {
      expect(typeof chip.label).toBe('string');
      expect(chip.label.trim().length).toBeGreaterThan(0);
      expect(typeof chip.query).toBe('string');
      const qKey = chip.query.trim().toUpperCase();
      expect(seenQuickTargets.has(qKey)).toBe(false);
      expect(seenIds.has(qKey)).toBe(true);
      seenQuickTargets.add(qKey);
    }
  });

  it('SearchBar.jsx uses examples.json as the single source of truth for quick chips', () => {
    const src = fs.readFileSync(searchBarPath, 'utf-8');
    expect(src).toContain("examples.json");
    expect(src).not.toContain('P28482');
    expect(src).not.toContain('P10636');
  });
});
