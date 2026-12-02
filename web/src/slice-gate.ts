// Pre-flight for the Slice button.
//
// jobRequest() in actions.ts validates two things that can refuse a slice, but it only
// does so *after* the user presses Slice, so the failure arrives as a toast that names
// whatever the engine objected to rather than what the user just changed. Painting a
// model and then hitting a "can't be sliced yet" toast reads as a painting bug.
//
// This evaluates the same two conditions up front so the button can be disabled with the
// reason attached. It is advisory only: jobRequest() remains the authority and still
// throws. Anything this cannot determine returns null, so the button stays enabled and
// behaviour is unchanged.

import { methodSelectionProblem } from './profiles/capabilities';
import { methodAvailability } from './profiles/method-context';
import { validateProfileSubmission } from './profiles/submission';
import { effectiveConfig, type State } from './state/store';

export interface SliceBlock {
  /** Why slicing would fail, phrased for the user. */
  reason: string;
  /** What to do about it. */
  hint: string;
}

// useStore compares selector results by reference, so returning a fresh object each
// call re-renders forever (React error #185). Hand back the previous object whenever the
// text is unchanged.
let memo: SliceBlock | null = null;
const stable = (next: SliceBlock | null): SliceBlock | null => {
  if (!next) return (memo = null);
  if (memo && memo.reason === next.reason && memo.hint === next.hint) return memo;
  return (memo = next);
};

/**
 * Returns the reason a slice would be refused, or null when it should go through.
 * Mirrors the checks in jobRequest(); see the note above on why it is advisory.
 */
export function sliceBlock(s: State): SliceBlock | null {
  return stable(computeBlock(s));
}

function computeBlock(s: State): SliceBlock | null {
  if (s.objects.length === 0) return null;
  // jobRequest() waits for the profile library before validating presets. Without the
  // same guard, recordOf() finds nothing mid-load and we would report a false block.
  if (s.profileLibraryLoad.state !== 'ready') return null;

  // 1. Every selected preset must be a known, saved record.
  try {
    validateProfileSubmission(s);
  } catch (error) {
    const e = error as Error & { recovery?: string };
    return {
      reason: e.message,
      hint: e.recovery === 'save_profile'
        ? 'Open the unsaved-changes list beside Print settings and save or revert it.'
        : 'Repair the selected profile, then slice.',
    };
  }

  // 2. The chosen slicing method must exist in this engine build. Checked per object and
  //    per volume, since method can be overridden at either level.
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
    for (const config of configs) {
      const problem = methodSelectionProblem(availability, config);
      if (problem) {
        return {
          reason: problem.reason,
          hint: problem.recovery === 'update_engine'
            ? 'Choose a different slicing method under Print settings.'
            : 'Adjust the slicing method or printer, then slice.',
        };
      }
    }
  } catch {
    // Availability could not be determined; do not block on a guess.
    return null;
  }

  return null;
}
