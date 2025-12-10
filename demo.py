"""Small demo showing how nodes auto-populate their reactions from datasets."""

from nodes import EnzymeNode, RegulatorNode, UniqueNode


def main() -> None:
    glucose = UniqueNode("glucose")
    print(f"{glucose.identifier} participates in {len(glucose.reactions)} reactions:")
    for reaction in sorted(glucose.reactions):
        print(f"  - {reaction}")

    hexokinase = EnzymeNode("hexokinase")
    print(f"\n{hexokinase.name} catalyzes {len(hexokinase.catalyzed_reactions)} reactions:")
    for reaction in sorted(hexokinase.catalyzed_reactions):
        print(f"  - {reaction}")

    atp_regulation = RegulatorNode("ATP")
    positives = [r for r, flag in atp_regulation.regulations.items() if flag]
    negatives = [r for r, flag in atp_regulation.regulations.items() if not flag]
    print(f"\nATP acts as a positive regulator in {len(positives)} reactions.")
    print(f"ATP acts as a negative regulator in {len(negatives)} reactions.")


if __name__ == "__main__":
    main()
