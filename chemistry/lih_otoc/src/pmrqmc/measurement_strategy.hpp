#pragma once

// Direct-only compatibility layer for the frozen ordinary PMRQMC core.
// No projected, route, Q, Q_sec, or full-Hilbert observable types are present.

enum class OperatorMeasurementType { Direct };
enum class ObservableKind { Ordinary, OTOC };
enum class MeasurementPreparationResult { SUCCESS, UNSUPPORTED };
enum class OperatorCompileStatus { Ready, Unsupported };

struct ObservableRequest { const char* name=""; int index=-1; bool specialized=false; };

struct CompiledObservable {
    OperatorMeasurementType measurement_type=OperatorMeasurementType::Direct;
    MeasurementPreparationResult result=MeasurementPreparationResult::SUCCESS;
    OperatorCompileStatus status=OperatorCompileStatus::Ready;
    ObservableKind kind=ObservableKind::Ordinary;
    ObservableRequest request{};
    bool direct_attempted=false;
    bool direct_succeeded=false;
    bool projected_attempted=false;
    const char* diagnostic="direct-only ordinary observable";
};

// Compatibility symbols required by ordinary mainQMC's non-custom-observable
// branches.  They are fixed empty/false data, never projected measurements.
static const bool M_projected_zero[1]={false};
static const bool M_projected_fallback[1]={false};
static const int MNop[1]={0};

inline CompiledObservable compile_observable(const ObservableRequest& request,
                                             bool is_diagonal, bool direct_canonical_available) {
    CompiledObservable c; c.request=request; c.direct_attempted=true;
    // The frozen ordinary core asks the measurement layer to prepare its
    // diagonal H and H^2 observables during startup.  They are already native
    // ordinary PMR quantities, so accept them without introducing another
    // operator representation.
    c.direct_succeeded=is_diagonal || direct_canonical_available;
    if (is_diagonal) c.diagnostic="ordinary diagonal observable";
    if(!c.direct_succeeded){
        c.result=MeasurementPreparationResult::UNSUPPORTED;
        c.status=OperatorCompileStatus::Unsupported;
        c.diagnostic="direct-only build: ordinary observable is not canonical";
    }
    return c;
}
