// What match.circuit.json is made from, with tscircuit 0.0.3398.
const Pad = ({ name, x, y }) => (
  <chip name={name} pcbX={x} pcbY={y} footprint={<footprint><smtpad portHints={["pin1"]} shape="rect" width="0.6mm" height="0.6mm" pcbX={0} pcbY={0} /></footprint>} />
)
export default () => (
  <board width="22mm" height="14mm" thickness="0.37mm">
    <net name="GND" />
    <Pad name="J1" x={-7} y={0} />
    <inductor name="L1" inductance="2.7nH" footprint="0402" pcbX={1.5} pcbY={0} />
    <capacitor name="C1" capacitance="1pF" footprint="0402" pcbX={5} pcbY={-0.51} pcbRotation={270} />
    <Pad name="J2" x={7} y={5} />
    <trace from=".J1 > .pin1" to=".L1 > .pin1" thickness="0.55mm" />
    <trace from=".L1 > .pin2" to=".C1 > .pin1" thickness="0.55mm" />
    <trace from=".C1 > .pin1" to=".J2 > .pin1" thickness="0.55mm" />
    <trace from=".C1 > .pin2" to=".V1 > .top" thickness="0.3mm" />
    <via name="V1" pcbX={5} pcbY={-2} fromLayer="top" toLayer="bottom" holeDiameter="0.2mm" outerDiameter="0.4mm" connectsTo="net.GND" />
    <copperpour connectsTo="net.GND" layer="bottom" />
  </board>
)
