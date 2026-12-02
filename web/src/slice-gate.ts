// Pre-flight for the Slice button.
//
// jobRequest() in actions.ts validates several things that can refuse a slice, but it
// only does so *after* the user presses Slice, so the failure arrives as a toast naming
// whatever the engine objected to rather than what the user just changed. Painting a
// model and then hitting a "can't be sliced yet" toast reads as a painting bug.
//
// This evaluates the same conditions up front so the button can be disabled with the
// reasons shown beside it. It is advisory only: jobRequest() remains the authority and
// still throws. Anything this cannot determine yields no block, so the button stays
// enabled and behaviour is unchanged.

import { sliceUsedSlots } from './printers/slot-check';
import { methodSelectionProblem } from './profiles/capabilities';
import { methodAvailability } from './profiles/method-context';
import { slotFilaments } from './profiles/slots';
import { recordOf } from './profiles/view';
import { validateProfileSubmission } from './profiles/submission';
import { effectiveConfig, type State } from './state/store';

export interface SliceBlock {
  /** Why slicing would fail, phrased for the user. */
  reason: string;
  /** What to do about it. */
  hint: string;
}

// useStore compares selector results by reference, so returning a fresh array each call
// re-renders forever (React error #185). Hand back the previous array when the text is
// unchanged. EMPTY is a single frozen instance for the common "nothing wrong" case.
const EMPTY: readonly SliceBlock[] = Object.freeze([]);
let memo: readonly SliceBlock[] = EMPTY;
const key = (b: readonly SliceBlock[]) => b.map((x) => `${x.reason}\u0000${x.hint}`).join('\u0001');
const stable = (next: SliceBlock[]): readonly SliceBlock[] => {
  if (next.length === 0) return (memo = EMPTY);
  if (key(memo) === key(next)) return memo;
  return (memo = Object.freeze(next));
};

/**
 * Every reason a slice would be refused right now, or an empty array when it should go
 * through. Mirrors the checks in jobRequest(); see the note above on why it is advisory.
 */
export function sliceBlocks(s: State): readonly SliceBlock[] {
  return stable(collect(s));
}

function collect(s: State): SliceBlock[] {
  const blocks: SliceBlock[] = [];
  if (s.objects.length === 0) return blocks;
  // jobRequest() waits for the profile library before validating presets. Without the
  // same guard, recordOf() finds nothing mid-load and we would report a block that is
  // not real.
  if (s.profileLibraryLoad.state !== 'ready') return blocks;

  // 1. Every selected preset must be a known, saved record.
  try {
    validateProfileSubmission(s);
  } catch (error) {
    const e = error as Error & { recovery?: string };
    blocks.push({
      reason: e.message,
      hint: e.recovery === 'save_profile'
        ? 'Save or revert it in the changes list beside Print settings.'
        : 'Repair the selected profile, then slice.',
    });
  }

  // 2. The chosen slicing method must exist in this engine build. Checked per object and
  //    per volume, since the method can be overridden at either level.
  try {
    const availability = methodAvailability(s);
    const global = effectiveConfig(s, 'process');
    const configs = [
      global,
      ...s.objects.flatMap((o) => [
        { ...global, ...o.settings },
        ...(o.volumes ?? []).map((v) => ({ ...global, ...o.settings, ...v.settings })),
      ]),
    ];
    const seen = new Set<string>();
    for (const config of configs) {
      const problem = methodSelectionProblem(availability, config);
      if (problem && !seen.has(problem.reason)) {
        seen.add(problem.reason);
        blocks.push({
          reason: problem.reason,
          hint: problem.recovery === 'update_engine'
            ? 'Pick another slicing method under Print settings.'
            : 'Adjust the slicing method or printer, then slice.',
        });
      }
    }
  } catch {
    // Availability could not be determined; do not block on a guess.
  }

  // 3. Filaments actually used must have compatible nozzle temperatures. The engine
  //    (Print.cpp) refuses the slice otherwise, but only once a filament is genuinely
  //    used -- so painting a second colour is what finally triggers it, and the error
  //    never mentions painting. Mirrored here so the pairing is named up front.
  try {
    const print = effectiveConfig(s, 'process');
    const optedOut = String(print.allow_mix_temp ?? '') === '1' || print.allow_mix_temp === true;
    if (!optedOut) {
      const names = slotFilaments(s);
      const used = [...sliceUsedSlots(s)].filter((n) => n > 0).sort((a, b) => a - b);
      // Filament temperatures are per-extruder lists ("220,220,220,..."), so Number()
      // on the raw value is NaN. Take the first entry.
      const first = (v: unknown) => Number(String(v ?? '').split(',')[0]);
      const info = used.map((slot) => {
        // sliceUsedSlots is 1-based; effectiveConfig indexes filaments from 0.
        const c = effectiveConfig(s, 'filament', slot - 1);
        return {
          slot,
          name: recordOf(s, 'filament', names[slot - 1] ?? '')?.name || `Slot ${slot}`,
          temp: first(c.nozzle_temperature),
          lo: first(c.nozzle_temperature_range_low),
          hi: first(c.nozzle_temperature_range_high),
        };
      }).filter((f) => Number.isFinite(f.temp) && Number.isFinite(f.lo) && Number.isFinite(f.hi) && f.lo < f.hi);
      for (const a of info) {
        const clash = info.find((b) => b.slot !== a.slot && (a.temp < b.lo || a.temp > b.hi));
        if (clash) {
          blocks.push({
            reason: `${a.name} at ${a.temp} \u00b0C is outside ${clash.name}'s recommended ${clash.lo}\u2013${clash.hi} \u00b0C.`,
            hint: 'Use filaments with overlapping temperatures, or enable Remove mixed temperature restriction in Preferences.',
          });
          break;
        }
      }
    }
  } catch {
    // Temperatures unreadable; leave it to the engine.
  }

  return blocks;
}
