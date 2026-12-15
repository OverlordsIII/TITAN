"""Hospital proximity and SES assumptions from the team's original extension.yml."""

import random
from copy import deepcopy

from titan.features.haart import HAART

# Illustrative assumptions, not measured distances or individual Scott County data.
MAX_DISTANCE_KM = 50.0
DISTANCE_SCALE_KM = 20.0
MIN_SES_ACCESS = 0.25
DROPOUT_INCREASE = 0.05
ADHERENCE_LOSS_INCREASE = 0.05


def access_score(km, ses):
    distance = 1.0 / (1.0 + km / DISTANCE_SCALE_KM)
    resources = MIN_SES_ACCESS + (1.0 - MIN_SES_ACCESS) * ses
    return distance * resources


def assign_access(pop, seed, enabled):
    """Generate identical synthetic profiles for both arms, independent of TITAN's RNG."""
    rng = random.Random(seed + 1000)
    for a in sorted(pop.all_agents, key=lambda x: x.id):
        a.hospital_distance = rng.uniform(0.0, MAX_DISTANCE_KM)
        a.ses = rng.uniform(0.0, 1.0)
        a.access = access_score(a.hospital_distance, a.ses)
        assert not a.haart.active and not a.haart.ever and not a.hiv.active
        if enabled:
            a.haart = HospitalTreatment(a)


class HospitalTreatment(HAART):
    """Keep Junye's ART coverage caps and treatment levels, adding access effects."""

    def initiate(self, rand_gen, haart_params, init_or_prob):
        # TITAN checks the sex-specific coverage cap before calling this method.
        if init_or_prob == "prob":
            if rand_gen.random() >= self.agent.access:
                return
            haart_params = deepcopy(haart_params)
            haart_params.adherence.prob *= self.agent.access
        super().initiate(rand_gen, haart_params, init_or_prob)

    def update_agent(self, model):
        if not self.active:
            # Retain TITAN's diagnosis check, eligibility and enrollment cap.
            return super().update_agent(model)
        a = self.agent
        if not a.hiv.dx or model.time < model.params.hiv.start_time:
            return
        base = (
            a.location.params.demographics[a.race]
            .sex_type[a.sex_type]
            .drug_type[a.drug_type]
            .haart
        )
        barrier = 1.0 - a.access
        dropout = min(1.0, base.discontinue + DROPOUT_INCREASE * barrier)
        loss = min(1.0, base.adherence.discontinue + ADHERENCE_LOSS_INCREASE * barrier)
        rng = model.run_random
        if rng.random() < dropout:
            self.active = self.adherent = False
            self.remove_agent(a)
            model.art_dropouts += 1
        elif self.adherent and rng.random() < loss:
            self.adherent = False
            self.level = rng.randint(1, 4)
            model.adherence_losses += 1
        elif not self.adherent and rng.random() < base.adherence.become * a.access:
            self.adherent = True
            self.level = 5
