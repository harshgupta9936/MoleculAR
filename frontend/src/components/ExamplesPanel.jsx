import { useDeferredValue, useEffect, useMemo, useRef, useState } from 'react';
import examplesData from '../data/examples.json';

export function ExamplesPanel({
  isOpen,
  mode,
  onClose,
  onSelectExample,
}) {
  const [filterText, setFilterText] = useState('');
  const [prevKey, setPrevKey] = useState(`${isOpen}:${mode}`);
  const panelRef = useRef(null);
  const filterInputRef = useRef(null);

  const currentKey = `${isOpen}:${mode}`;
  if (currentKey !== prevKey) {
    setPrevKey(currentKey);
    if (filterText !== '') {
      setFilterText('');
    }
  }

  const deferredFilter = useDeferredValue(filterText);

  const categories = useMemo(() => {
    const modeData = mode === 'target' ? examplesData.target : examplesData.drug;
    const rawCategories = modeData?.categories || [];
    const q = deferredFilter.trim().toLowerCase();
    if (!q) return rawCategories;

    return rawCategories
      .map((cat) => ({
        ...cat,
        items: cat.items.filter((item) => {
          const labelMatch = item.label?.toLowerCase().includes(q);
          const nameMatch = item.name?.toLowerCase().includes(q);
          const idMatch = item.id?.toLowerCase().includes(q);
          const geneMatch = item.gene?.toLowerCase().includes(q);
          return Boolean(labelMatch || nameMatch || idMatch || geneMatch);
        }),
      }))
      .filter((cat) => cat.items.length > 0);
  }, [mode, deferredFilter]);

  const totalVisible = useMemo(
    () => categories.reduce((sum, cat) => sum + cat.items.length, 0),
    [categories]
  );

  // Focus filter input when opened and handle Escape + Tab focus trap
  useEffect(() => {
    if (!isOpen) return;

    const timer = requestAnimationFrame(() => {
      filterInputRef.current?.focus();
    });

    const handleKeyDown = (e) => {
      if (e.key === 'Escape') {
        e.preventDefault();
        onClose();
        return;
      }

      if (e.key === 'Tab' && panelRef.current) {
        const focusables = panelRef.current.querySelectorAll(
          'button:not([disabled]), input:not([disabled]), [tabindex]:not([tabindex="-1"])'
        );
        if (focusables.length === 0) return;

        const first = focusables[0];
        const last = focusables[focusables.length - 1];

        if (e.shiftKey && document.activeElement === first) {
          e.preventDefault();
          last.focus();
        } else if (!e.shiftKey && document.activeElement === last) {
          e.preventDefault();
          first.focus();
        }
      }
    };

    document.addEventListener('keydown', handleKeyDown);
    return () => {
      cancelAnimationFrame(timer);
      document.removeEventListener('keydown', handleKeyDown);
    };
  }, [isOpen, onClose]);

  if (!isOpen) return null;

  const isTarget = mode === 'target';

  return (
    <div
      className="examples-backdrop"
      onClick={onClose}
      role="presentation"
    >
      <aside
        ref={panelRef}
        className="examples-panel"
        role="dialog"
        aria-modal="true"
        aria-labelledby="examples-panel-title"
        onClick={(e) => e.stopPropagation()}
      >
        <div className="examples-sheet-handle" aria-hidden="true" />

        <div className="examples-panel-header">
          <div>
            <h2 id="examples-panel-title" className="examples-panel-title">
              {isTarget ? 'Target Examples' : 'Drug Examples'}
            </h2>
          </div>
          <button
            type="button"
            className="modal-close-btn examples-close-btn"
            onClick={onClose}
            aria-label="Close examples panel"
          >
            ×
          </button>
        </div>

        <div className="examples-filter-bar">
          <label htmlFor="examples-filter-input" className="sr-only">
            Filter examples
          </label>
          <input
            ref={filterInputRef}
            id="examples-filter-input"
            type="text"
            className="examples-filter-input"
            value={filterText}
            onChange={(e) => setFilterText(e.target.value)}
            placeholder={
              isTarget
                ? 'Filter by UniProt ID, gene, or protein name...'
                : 'Filter by drug name...'
            }
            aria-label="Filter examples"
            autoComplete="off"
            spellCheck="false"
          />
          {filterText && (
            <button
              type="button"
              className="examples-filter-clear"
              onClick={() => {
                setFilterText('');
                filterInputRef.current?.focus();
              }}
              aria-label="Clear filter"
            >
              ×
            </button>
          )}
        </div>

        <div className="sr-only" aria-live="polite">
          {totalVisible} {totalVisible === 1 ? 'example' : 'examples'} shown
        </div>

        <div className="examples-panel-body">
          {categories.length === 0 ? (
            <div className="examples-empty">
              No matching examples found.
            </div>
          ) : (
            categories.map((category) => (
              <section key={category.name} className="examples-group">
                <h3 className="examples-group-title">
                  {category.name} ({category.items.length})
                </h3>
                <div
                  className={
                    isTarget ? 'examples-target-list' : 'examples-drug-grid'
                  }
                >
                  {category.items.map((item) => (
                    <button
                      key={item.id || item.chembl_id || item.query}
                      type="button"
                      className={
                        isTarget ? 'example-target-btn' : 'example-drug-btn'
                      }
                      onClick={() => onSelectExample(item.query)}
                      aria-label={
                        isTarget
                          ? `${item.id}, ${item.label || item.name}`
                          : item.name
                      }
                    >
                      {isTarget ? (
                        <>
                          <span className="example-target-id mono-num">
                            {item.id}
                          </span>
                          <span className="example-target-name">
                            {item.label || item.name}
                          </span>
                        </>
                      ) : (
                        <span className="example-drug-name">{item.name}</span>
                      )}
                    </button>
                  ))}
                </div>
              </section>
            ))
          )}
        </div>

        <div className="examples-panel-footer">
          {isTarget
            ? 'Protein names: UniProt (CC BY 4.0)'
            : 'Drug names: ChEMBL (CC BY-SA 3.0)'}
        </div>
      </aside>
    </div>
  );
}
